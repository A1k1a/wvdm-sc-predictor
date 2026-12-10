"""Benchmark, out-of-sample holdout validation, and bond-angle phase curve loaders."""

import json
import math
from pathlib import Path
from typing import Dict, List, Optional, Tuple
import numpy as np
from scipy.stats import spearmanr

from .kernel import WvdMPairingKernel
from .models import CrystalMicrocavityParams
from .simulator import WvdMPhaseLockingSimulator


def _resolve_data_file(filename: str) -> Path:
    repo_path = Path(__file__).resolve().parent.parent / "data" / filename
    pkg_path = Path(__file__).resolve().parent / "data" / filename
    if pkg_path.is_file():
        return pkg_path
    if repo_path.is_file():
        return repo_path
    raise FileNotFoundError(f"Could not locate data/{filename} at {repo_path}")


def _load_json_entries(path: Path, provenance_label: str) -> List[CrystalMicrocavityParams]:
    payload = json.loads(path.read_text(encoding="utf-8"))
    items: List[CrystalMicrocavityParams] = []
    for entry in payload["benchmarks"]:
        items.append(
            CrystalMicrocavityParams(
                name=entry["name"],
                d_inplane=float(entry["d_inplane"]),
                d_z_intra=float(entry["d_z_intra"]),
                d_z_inter=float(entry["d_z_inter"]),
                eff_mass_ratio=float(entry["eff_mass_ratio"]),
                fermi_energy_ev=float(entry["fermi_energy_ev"]),
                eps_inplane=float(entry["eps_inplane"]),
                eps_z_intra=float(entry["eps_z_intra"]),
                eps_z_inter=float(entry["eps_z_inter"]),
                bond_angle_inplane_deg=float(entry["bond_angle_inplane_deg"]),
                bond_angle_z_deg=float(entry["bond_angle_z_deg"]),
                mag_suscept=float(entry["mag_suscept"]),
                n_planes_per_cell=int(entry.get("n_planes_per_cell", 1)),
                dim_type=str(entry.get("dim_type", "2D-Single")),
                archetype=str(entry.get("archetype", "Linear-Bridge")),
                soc_lock_factor=float(entry.get("soc_lock_factor", 0.0)),
                lattice_stiffness_theta_k=float(entry.get("lattice_stiffness_theta_k", 350.0)),
                carrier_occupancy=float(entry.get("carrier_occupancy", 1.0)),
                static_eps0=float(entry.get("static_eps0", 20.0)),
                coord_z_inplane=float(entry.get("coord_z_inplane", 4.0)),
                coord_z_out=float(entry.get("coord_z_out", 2.0)),
                ferromagnetic_moment_mub=float(entry.get("ferromagnetic_moment_mub", 0.0)),
                formula=entry.get("formula"),
                material_id=entry.get("material_id"),
                spacegroup=entry.get("spacegroup"),
                exp_tc_k=(float(entry["exp_tc_k"]) if entry.get("exp_tc_k") is not None else None),
                input_mode=provenance_label,
                notes=str(entry.get("notes", "")),
                citations=list(entry.get("citations", [])),
            )
        )
    return items


def get_canonical_benchmarks(json_path: Optional[Path] = None) -> List[CrystalMicrocavityParams]:
    """Load the 15 literature-cited benchmark systems from `data/benchmarks.json`."""
    path = json_path or _resolve_data_file("benchmarks.json")
    return _load_json_entries(path, "Literature/DFT-Curated (data/benchmarks.json)")


def get_holdout_validation_set(json_path: Optional[Path] = None) -> List[CrystalMicrocavityParams]:
    """Load the 8 untuned out-of-sample holdout systems from `data/holdout_validation.json`."""
    path = json_path or _resolve_data_file("holdout_validation.json")
    return _load_json_entries(path, "Out-of-Sample Holdout (data/holdout_validation.json)")


def get_pure_mode_b_blind_manifest(json_path: Optional[Path] = None) -> Dict[str, object]:
    """Load the 20-material locked-code pure-CIF (`Mode B`) adversarial blind manifest."""
    path = json_path or _resolve_data_file("blind_mode_b_20.json")
    return json.loads(path.read_text(encoding="utf-8"))


def compute_validation_metrics(
    pred_tcs: List[float], exp_tcs: List[float]
) -> Dict[str, float]:
    """Compute separated classification (FPR, FNR, Balanced Acc) and regression (All MAE & SC-Only MAE) metrics."""
    preds = np.asarray(pred_tcs, dtype=np.float64)
    exps = np.asarray(exp_tcs, dtype=np.float64)

    if preds.ndim != 1 or preds.shape != exps.shape or not preds.size:
        raise ValueError("Expected equally sized, nonempty vectors")
    if not np.isfinite([preds, exps]).all() or min(preds.min(), exps.min()) < 0:
        raise ValueError("Temperatures must be finite and nonnegative")
    neg_mask = exps <= 0.01
    pos_mask = ~neg_mask
    n_neg = int(np.sum(neg_mask))
    n_pos = int(np.sum(pos_mask))

    false_positives = int(np.sum(preds[neg_mask] > 1.0)) if n_neg > 0 else 0
    false_negatives = int(np.sum(preds[pos_mask] <= 1.0)) if n_pos > 0 else 0
    fpr = (false_positives / n_neg) if n_neg > 0 else math.nan
    fnr = (false_negatives / n_pos) if n_pos > 0 else math.nan
    tpr = 1.0 - fnr
    tnr = 1.0 - fpr
    bal_acc = 0.5 * (tpr + tnr) if (n_pos > 0 and n_neg > 0) else math.nan

    mae_all = float(np.mean(np.abs(preds - exps)))
    rmse_all = float(np.sqrt(np.mean((preds - exps) ** 2)))
    sc_only_mae = float(np.mean(np.abs(preds[pos_mask] - exps[pos_mask]))) if n_pos > 0 else math.nan
    sc_only_rmse = float(np.sqrt(np.mean((preds[pos_mask] - exps[pos_mask]) ** 2))) if n_pos > 0 else math.nan

    ss_res = float(np.sum((preds - exps) ** 2))
    ss_tot = float(np.sum((exps - np.mean(exps)) ** 2))
    r2 = 1.0 - ss_res / ss_tot if ss_tot > 0 else math.nan
    rho = float(spearmanr(preds, exps)[0]) if np.ptp(preds) and np.ptp(exps) else math.nan

    return {
        "false_positives": false_positives,
        "false_negatives": false_negatives,
        "n_systems": float(len(exps)),
        "n_superconductors": float(n_pos),
        "n_negative_controls": float(n_neg),
        "false_positive_rate_pct": round(fpr * 100.0, 2),
        "false_negative_rate_pct": round(fnr * 100.0, 2),
        "balanced_accuracy_pct": round(bal_acc * 100.0, 2),
        "spearman_rho": round(rho, 4),
        "mae_k": round(mae_all, 2),
        "rmse_k": round(rmse_all, 2),
        "sc_only_mae_k": round(sc_only_mae, 2),
        "sc_only_rmse_k": round(sc_only_rmse, 2),
        "r2_score": round(r2, 4),
    }


def scan_la3ni2o7_bond_angle_curve(
    angles_deg: Optional[List[float]] = None,
    device: Optional[str] = None,
    grid_size: Tuple[int, int, int] = (16, 16, 8),
    sweeps: int = 140,
) -> List[Dict[str, float]]:
    """Simulate La3Ni2O7 Tc across the Amam -> I4/mmm apical bond-angle transition (166..180 deg).

    Interpolates lattice compression & dielectric confinement smoothly from the ambient
    0 GPa Amam structure (phi_apical = 168.0 deg) to the 15 GPa I4/mmm structure (179.5 deg),
    reproducing the pressure-induced superconducting onset reported in Sun et al., Nature 2023.
    """
    if angles_deg is None:
        angles_deg = [166.0, 168.0, 170.0, 172.0, 174.0, 176.0, 178.0, 179.5, 180.0]

    kernel = WvdMPairingKernel()
    sim = WvdMPhaseLockingSimulator(device=device)
    curve: List[Dict[str, float]] = []

    for ang in angles_deg:
        # Progress parameter s in [0, 1] across the 0 GPa (168 deg) -> 15 GPa (179.5 deg) transition
        s = min(max((ang - 168.0) / 11.5, 0.0), 1.05)
        approx_p_gpa = round(max(0.0, 15.0 * ((ang - 168.0) / 11.5)), 1)

        mat = CrystalMicrocavityParams(
            name=f"La3Ni2O7 (phi={ang:.1f} deg)",
            d_inplane=3.83 - 0.07 * min(s, 1.0),
            d_z_intra=3.95 - 0.27 * min(s, 1.0),
            d_z_inter=6.65 - 0.17 * min(s, 1.0),
            eff_mass_ratio=2.80 - 0.30 * min(s, 1.0),
            fermi_energy_ev=0.85 + 0.05 * min(s, 1.0),
            eps_inplane=10.5 + 5.0 * min(s, 1.0),
            eps_z_intra=11.0 + 11.5 * min(s, 1.0),
            eps_z_inter=4.5 + 1.3 * min(s, 1.0),
            bond_angle_inplane_deg=min(166.5 + 11.5 * s, 180.0),
            bond_angle_z_deg=ang,
            mag_suscept=1.40 + 0.75 * min(s, 1.0),
            n_planes_per_cell=2,
            dim_type="2D-Bilayer",
            archetype="Linear-Bridge",
            lattice_stiffness_theta_k=390.0 + 70.0 * min(s, 1.0),
            formula="La3Ni2O7",
            spacegroup=("Amam" if ang < 173.5 else "I4/mmm"),
        )
        cb = kernel.evaluate(mat)
        res = sim.simulate(mat, cb, grid_size=grid_size, n_equil=sweeps, n_meas=sweeps)
        curve.append(
            {
                "apical_angle_deg": round(ang, 1),
                "approx_pressure_gpa": approx_p_gpa,
                "waveguide_trans_z": cb.waveguide_trans_z,
                "k_xy_mev": cb.k_xy_mev,
                "k_z_intra_mev": cb.k_z_intra_mev,
                "wmri": cb.wmri_score,
                "predicted_tc_k": res.predicted_tc_k,
            }
        )
    return curve
