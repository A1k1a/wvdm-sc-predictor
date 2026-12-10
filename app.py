#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Interactive Gradio Web Demo for `wvdm-sc-predictor` (Hugging Face Spaces & Local Ready).

Usage:
    pip install gradio
    python app.py
"""

from dataclasses import replace
import os
from pathlib import Path
import tempfile

os.environ.setdefault("MPLCONFIGDIR", "/tmp/mpl_wvdm_gradio")

import numpy as np

from wvdm_sc.benchmarks import get_canonical_benchmarks
from wvdm_sc.feature_extractor import extract_from_file
from wvdm_sc.kernel import K_B_EV, WvdMPairingKernel
from wvdm_sc.report import unresolved_crossing
from wvdm_sc.simulator import WvdMPhaseLockingSimulator
from wvdm_sc.validation_uq import quantify_material_uncertainty

REPO_ROOT = Path(__file__).resolve().parent
PRESET_MAP = {
    "YBa2Cu3O7 — Bilayer Cuprate (Exp Tc = 93.0 K)": "YBa2Cu3O7",
    "La3Ni2O7 (15 GPa) — Pressurized Nickelate (Exp Tc = 80.0 K)": "La3Ni2O7 (15 GPa",
    "La3Ni2O7 (0 GPa) — Ambient Tilted Control (Exp Tc = 0.0 K)": "La3Ni2O7 (Ambient, Amam)",
    "HgBa2Ca2Cu3O8 — Trilayer Cuprate (Exp Tc = 134.0 K)": "Hg-1223",
    "MgB2 — Coaxial Covalent Boride (Exp Tc = 39.0 K)": "MgB2",
    "CaC6 — Coaxial Aromatic Intercalate (Exp Tc = 11.5 K)": "CaC6",
    "LaO0.5F0.5BiS2 — Polar Chalcogenide Cavity (Exp Tc = 10.6 K)": "LaO0.5F0.5BiS2",
    "CsV3Sb5 — Kagome Heavy-SOC Metal (Exp Tc = 2.5 K)": "CsV3Sb5",
    "Cu — FCC Simple Metal Negative Control (Exp Tc = 0.0 K)": "Cu (FCC",
}


def resolve_preset(preset_label: str):
    if preset_label not in PRESET_MAP:
        raise ValueError(f"Unknown preset: {preset_label}")
    needle = PRESET_MAP[preset_label]
    matches = [m for m in get_canonical_benchmarks() if needle in m.name or needle == m.formula]
    if len(matches) != 1:
        raise ValueError(f"Expected one benchmark for {preset_label}, found {len(matches)}")
    return matches[0]


def predict_crystal(
    preset_label: str,
    cif_file,
    override_surgery: bool,
    n_occ_slider: float,
    bond_angle_slider: float,
    eps_scale_slider: float,
):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    kernel = WvdMPairingKernel()
    sim = WvdMPhaseLockingSimulator()

    source_note = ""
    if cif_file is not None:
        cif_path = Path(cif_file.name if hasattr(cif_file, "name") else str(cif_file))
        mat = extract_from_file(str(cif_path))
        source_note = f"Uploaded crystal structure `{cif_path.name}` (Mode B automatic extraction)"
    else:
        mat = resolve_preset(preset_label)
        source_note = f"Benchmark preset `{mat.name}`"

    if override_surgery:
        mat = replace(
            mat,
            exp_tc_k=None,
            carrier_occupancy=float(n_occ_slider),
            bond_angle_z_deg=float(bond_angle_slider),
            eps_inplane=max(1.0, float(mat.eps_inplane) * float(eps_scale_slider)),
            eps_z_intra=max(1.0, float(mat.eps_z_intra) * float(eps_scale_slider)),
            eps_z_inter=max(1.0, float(mat.eps_z_inter) * float(eps_scale_slider)),
            static_eps0=max(1.0, float(mat.static_eps0) * float(eps_scale_slider)),
        )
        source_note += (
            f" + In-Silico Surgery (`n_occ={n_occ_slider:.2f}`, "
            f"`φ_apical={bond_angle_slider:.1f}°`, `ε×{eps_scale_slider:.2f}`)"
        )

    cb = kernel.evaluate(mat)
    t_max = max(60.0, min(340.0, max(cb.pseudogap_t_star_k * 1.45, 160.0)))
    res = sim.simulate(
        mat,
        cb,
        grid_size=(16, 16, 10),
        temp_range_k=(2.0, t_max, 44),
        n_equil=140,
        n_meas=140,
        seed=42,
    )

    lam_ab_str = f"{res.lambda_ab0_nm:.0f} nm" if np.isfinite(res.lambda_ab0_nm) else "∞ (No Meissner)"
    lam_c_str = f"{res.lambda_c0_nm:.0f} nm" if np.isfinite(res.lambda_c0_nm) else "∞"
    exp_str = f"{mat.exp_tc_k:.1f} K" if mat.exp_tc_k is not None else "No matching measurement"
    twg_max = max(cb.waveguide_trans_xy, cb.waveguide_trans_z) * 100.0
    uq = quantify_material_uncertainty(mat, n_samples=200)

    summary_md = f"""### Prediction Summary — {mat.formula or mat.name}
* **Input Source**: {source_note}
* **Ground-State Regime**: **{res.phase_state}** (Solver backend: `{res.device_used}`)

| Metric | Predicted Value | Physical Interpretation |
| :--- | :--- | :--- |
| **Critical Temperature *T*<sub>c</sub>** | **{res.predicted_tc_k:.1f} K** (Approx. MC block range: `[{res.tc_ci_low_k:.1f}, {res.tc_ci_high_k:.1f}] K`) | Macroscopic 3D XY superfluid phase-locking onset (Exp: `{exp_str}`) |
| **Prior & Calibration UQ ({uq.input_mode.split()[0]} {uq.input_mode.split()[1]})** | **Median {uq.median_tc_k:.1f} K** (`Central 95% scenario range: [{uq.ci95_low_k:.1f}, {uq.ci95_high_k:.1f}] K`) | Scenario fractions *P*(*T*<sub>c</sub> > 1 K) = `{uq.prob_superconducting_pct:.0f}%` · *P*(*T*<sub>c</sub> > 77 K) = `{uq.prob_above_ln2_77k_pct:.0f}%` · Driver: `{uq.dominant_driver.split()[0]}` |
| **Pair-Formation Scale *T*\\*** | `{cb.pseudogap_t_star_k:.1f} K` | Local microcavity pairing crossover (*T*\\* ≥ *T*<sub>c</sub>) |
| **Microcavity Index (WMRI)** | `{cb.wmri_score:.2f}` | Dimension- & coordination-weighted resonance figure of merit |
| **London Penetration Depth λ<sub>ab</sub>(0) / λ<sub>c</sub>(0)** | `{lam_ab_str}` / `{lam_c_str}` | Zero-temperature Meissner magnetic screening lengths |
| **Effective Couplings (*J*<sub>xy</sub>, *J*<sub>z,intra</sub>, *J*<sub>z,inter</sub>)** | `{cb.k_xy_mev:.2f}`, `{cb.k_z_intra_mev:.2f}`, `{cb.k_z_inter_mev:.3f} meV` | Coarse-grained anisotropic Lawrence–Doniach Josephson stiffnesses |
| **Envelope Reach ξ<sub>env</sub> / Bridge *T*<sub>wg</sub>** | `{cb.xi_env_a:.2f} Å` / `{twg_max:.1f}%` | Beat-wave half-wavelength & waveguide radiative transmission |
"""

    unresolved = unresolved_crossing(cb, res)
    if unresolved:
        summary_md = (f"### {mat.name} — transition unresolved\n\n"
                      f"{source_note}. Extend and refine the {res.temps_k[0]:g}–{res.temps_k[-1]:g} K grid. "
                      "The endpoint cannot establish the phase or derived observables.")

    fig, ax1 = plt.subplots(figsize=(7.2, 4.0), dpi=160)
    ax1.plot(res.temps_k, res.helicity_site_mev, color="#0284c7", lw=2.3, label="In-Plane Helicity Modulus Υ_xy(T) [meV]")
    bkt_line = (2.0 / np.pi) * (K_B_EV * 1e3) * res.temps_k
    ax1.plot(res.temps_k, bkt_line, color="#64748b", lw=1.1, ls=":", label="(2/π) k_B T Reference Line")

    ax2 = ax1.twinx()
    ax2.plot(res.temps_k, res.order_param_r, color="#059669", lw=1.9, ls="--", label="Kuramoto Phase Coherence R(T)")
    ax2.set_ylim(-0.04, 1.06)
    ax2.set_ylabel("Macroscopic Phase Coherence  R(T)", color="#059669", fontweight="bold")

    if not unresolved and res.predicted_tc_k > 0.0:
        ax1.axvline(res.predicted_tc_k, color="#e11d48", lw=1.6, ls="--", label=f"Predicted Tc = {res.predicted_tc_k:.1f} K")

    ax1.set_xlabel("Temperature  T  (K)", fontweight="bold")
    ax1.set_ylabel("Sheet Helicity Modulus  Υ_xy  (meV)", color="#0284c7", fontweight="bold")
    ax1.set_title(f"3D Anisotropic XY Phase-Stiffness Curve — {mat.formula or mat.name}", fontweight="bold")
    ax1.grid(True, linestyle="--", alpha=0.28)

    l1, lb1 = ax1.get_legend_handles_labels()
    l2, lb2 = ax2.get_legend_handles_labels()
    ax1.legend(l1 + l2, lb1 + lb2, loc="upper right", fontsize=8.4)
    fig.tight_layout()
    return summary_md, fig


def build_demo():
    try:
        import gradio as gr
    except ImportError as exc:
        raise RuntimeError("Gradio is required for the web UI. Install it via: pip install gradio") from exc

    with gr.Blocks(title="wvdm-sc-predictor | 3D XY Superconductivity Engine") as demo:
        gr.Markdown(
            """
            # `wvdm-sc-predictor` — Interactive Superconducting Phase-Stiffness Explorer
            **Historical empirical model with one calibrated scale (`α_WvdM = 0.00755`) and fixed assumptions. Electromagnetic Microcavity & 3D Anisotropic XY Helicity-Modulus Solver**
            Select a benchmark material or upload any `.cif` / `POSCAR` crystal file, optionally apply *in-silico* crystal surgery (doping, bond-angle strain, dielectric cladding), and compute $T_c$, $\\lambda_{ab}(0)$, and $\\lambda_c(0)$ in seconds.
            """
        )

        with gr.Row():
            with gr.Column(scale=1):
                preset_dd = gr.Dropdown(
                    choices=list(PRESET_MAP.keys()),
                    value=list(PRESET_MAP.keys())[0],
                    label="1. Select Benchmark / Control Preset",
                )
                cif_upload = gr.File(
                    label="Or Upload Custom Crystal (.cif / POSCAR)",
                    file_types=[".cif", ".vasp", ".poscar"],
                )
                surgery_chk = gr.Checkbox(
                    value=False,
                    label="2. Enable In-Silico Crystal Surgery Overrides",
                )
                n_occ_sl = gr.Slider(0.05, 1.00, value=0.84, step=0.01, label="Carrier Occupancy / Doping (n_occ)")
                angle_sl = gr.Slider(155.0, 180.0, value=180.0, step=0.5, label="Axial Bridge Bond Angle φ (deg)")
                eps_sl = gr.Slider(0.50, 2.50, value=1.00, step=0.05, label="Dielectric Cladding Multiplier (ε / ε₀)")
                run_btn = gr.Button("Run 3D XY Phase-Locking Simulation", variant="primary")

            with gr.Column(scale=2):
                out_md = gr.Markdown()
                out_plot = gr.Plot(label="Thermodynamic Helicity Modulus & Phase Coherence")

        run_btn.click(
            fn=predict_crystal,
            inputs=[preset_dd, cif_upload, surgery_chk, n_occ_sl, angle_sl, eps_sl],
            outputs=[out_md, out_plot],
        )
        demo.load(
            fn=predict_crystal,
            inputs=[preset_dd, cif_upload, surgery_chk, n_occ_sl, angle_sl, eps_sl],
            outputs=[out_md, out_plot],
        )
    return demo


if __name__ == "__main__":
    app = build_demo()
    app.launch()
