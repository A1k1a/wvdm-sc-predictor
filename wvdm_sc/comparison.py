"""Paired historical comparison. Only the legacy LOFO comparator fits labels."""
import hashlib
import platform
from pathlib import Path

import numpy as np
import scipy
from scipy.constants import alpha

from .benchmarks import _resolve_data_file, compute_validation_metrics, get_holdout_validation_set
from .kernel import ALPHA_WVDM_CALIBRATED, WvdMPairingKernel
from .simulator import WvdMPhaseLockingSimulator, torch
from .validation_uq import assign_physical_family, get_all_measured_systems, run_lofo_cross_validation


def compare(device="cpu", lx=12, lz=8, sweeps=90):
    if lx < 8 or lx % 2 or lz < 2 or sweeps < 4:
        raise ValueError("Use even lx >= 8, lz >= 2 and at least four sweeps.")
    sources = ("comparison.py", "benchmarks.py", "kernel.py", "models.py", "simulator.py", "validation_uq.py")
    hashes = {f: hashlib.sha256(Path(__file__).with_name(f).read_bytes()).hexdigest() for f in sources}
    grid = (lx, lx, lz)
    sim = WvdMPhaseLockingSimulator(device=device)
    mats = get_all_measured_systems()
    hold = {m.name for m in get_holdout_validation_set()}
    if len({m.name for m in mats}) != len(mats):
        raise ValueError("Duplicate material identifier")
    trial = WvdMPairingKernel(alpha_wvdm=alpha)
    predictions = {}
    for m in mats:
        result = sim.simulate(m, trial.evaluate(m), grid_size=grid, n_equil=sweeps,
                              n_meas=sweeps, seed=42)
        predictions[m.name] = result.predicted_tc_k
    folds = run_lofo_cross_validation(device=device, grid_size=grid, sweeps=sweeps)["folds"]
    legacy = {r["name"]: r for f in folds for r in f.material_predictions}
    rows = []
    for m in mats:
        r = legacy[m.name]
        planes = m.n_planes_per_cell
        actual_lz = int(np.ceil(lz / (2 * planes))) * 2 * planes
        rows.append(dict(name=m.name, family=assign_physical_family(m), actual_lz=actual_lz,
                         split="historical_holdout" if m.name in hold else "benchmark",
                         measured=m.exp_tc_k, baseline=r["baseline_tc_k"],
                         alpha_em=predictions[m.name], legacy_lofo=r["lofo_tc_k"]))
    fold_alpha = {f.family: f.calibrated_alpha for f in folds}
    for m, row in zip(mats, rows):
        unresolved = []
        for mode, scale in (("baseline", ALPHA_WVDM_CALIBRATED), ("alpha_em", alpha),
                            ("legacy_lofo", fold_alpha[row["family"]])):
            cb = WvdMPairingKernel(scale).evaluate(m)
            if cb.passes_prescreen and row[mode] == 0:
                unresolved.append(mode)
        row["zero_without_resolved_crossing"] = unresolved
    groups = {"all": rows}
    for r in rows:
        for key in ("split", "family"):
            groups.setdefault(r[key], []).append(r)
    scores = {}
    for name, group in groups.items():
        scores[name] = {}
        for mode in ("baseline", "alpha_em", "legacy_lofo"):
            metrics = compute_validation_metrics([r[mode] for r in group], [r["measured"] for r in group])
            scores[name][mode] = {k: v if np.isfinite(v) else None for k, v in metrics.items()}
    return dict(protocol="Historical Mode A. Temperatures in K. Only legacy_lofo refits alpha "
                "per family. Its split scores are descriptive, not independent holdout tests. "
                "Both fixed variants retain empirical terms. Historical scores include unresolved zeros flagged per row. No strict Tc estimate.",
                seed=42, requested_grid=grid, equil=sweeps, measurements=sweeps,
                device=sim.device_str, python=platform.python_version(), numpy=np.__version__,
                scipy=scipy.__version__, torch=torch.__version__ if torch else None,
                prediction_threshold_k=1.0,
                source_sha256=hashes,
                data_sha256={f: hashlib.sha256(_resolve_data_file(f).read_bytes()).hexdigest()
                             for f in ("benchmarks.json", "holdout_validation.json")},
                baseline_alpha=ALPHA_WVDM_CALIBRATED, alpha_em=alpha,
                legacy_training_alpha=fold_alpha,
                scores=scores, materials=rows)
