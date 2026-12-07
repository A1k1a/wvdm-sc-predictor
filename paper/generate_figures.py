#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Generate publication-quality vector PDF figures for `paper/wvdm_superconductivity_paper.tex`."""

import json
import os
from pathlib import Path
import sys

os.environ.setdefault("MPLCONFIGDIR", "/tmp/mpl_wvdm_paper")

REPO_ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(REPO_ROOT))

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from wvdm_sc.benchmarks import (
    compute_validation_metrics,
    get_canonical_benchmarks,
    get_holdout_validation_set,
    scan_la3ni2o7_bond_angle_curve,
)
from wvdm_sc.kernel import K_B_EV, WvdMPairingKernel
from wvdm_sc.simulator import WvdMPhaseLockingSimulator


def setup_style() -> None:
    plt.rcParams.update(
        {
            "font.family": "DejaVu Serif",
            "font.size": 9.0,
            "axes.labelsize": 9.5,
            "axes.titlesize": 10.0,
            "legend.fontsize": 8.0,
            "xtick.labelsize": 8.5,
            "ytick.labelsize": 8.5,
            "axes.linewidth": 0.8,
            "grid.alpha": 0.25,
            "grid.linestyle": "--",
            "pdf.fonttype": 42,
            "ps.fonttype": 42,
        }
    )


def main() -> int:
    setup_style()
    fig_dir = Path(__file__).resolve().parent / "figures"
    fig_dir.mkdir(parents=True, exist_ok=True)

    kernel = WvdMPairingKernel()
    sim = WvdMPhaseLockingSimulator()

    # ------------------------------------------------------------------
    # 1. Run Mode A Benchmark (13 measured) + Holdout (8 measured)
    # ------------------------------------------------------------------
    bench_mats = [m for m in get_canonical_benchmarks() if m.exp_tc_k is not None]
    hold_mats = [m for m in get_holdout_validation_set() if m.exp_tc_k is not None]

    bench_exp, bench_pred, bench_labels = [], [], []
    ybco_sim = None
    ybco_cb = None
    for m in bench_mats:
        cb = kernel.evaluate(m)
        res = sim.simulate(m, cb, grid_size=(16, 16, 12), n_equil=140, n_meas=140)
        bench_exp.append(float(m.exp_tc_k))
        bench_pred.append(float(res.predicted_tc_k))
        bench_labels.append(m.formula or m.name.split()[0])
        if "YBCO" in m.name:
            ybco_cb = cb
            ybco_sim = sim.simulate(
                m, cb, grid_size=(20, 20, 8), temp_range_k=(4.0, 160.0, 48), n_equil=180, n_meas=180
            )

    hold_exp, hold_pred, hold_labels = [], [], []
    for m in hold_mats:
        cb = kernel.evaluate(m)
        res = sim.simulate(m, cb, grid_size=(16, 16, 12), n_equil=140, n_meas=140)
        hold_exp.append(float(m.exp_tc_k))
        hold_pred.append(float(res.predicted_tc_k))
        hold_labels.append(m.formula or m.name.split()[0])

    all_metrics = compute_validation_metrics(bench_pred + hold_pred, bench_exp + hold_exp)

    # Figure 1: Parity plot across 21 measured systems
    fig, ax = plt.subplots(figsize=(5.2, 4.2))
    lim = 270.0
    x_line = np.linspace(0.0, lim, 200)
    ax.plot(x_line, x_line, color="#333333", lw=1.1, ls="--", label="Exact Parity ($T_c^{\\mathrm{pred}} = T_c^{\\mathrm{exp}}$)")
    ax.fill_between(x_line, 0.82 * x_line - 3.0, 1.18 * x_line + 3.0, color="#999999", alpha=0.14, label="$\\pm 18\\%$ Envelope")

    ax.scatter(
        bench_exp,
        bench_pred,
        s=46,
        color="#1f77b4",
        edgecolor="black",
        linewidth=0.5,
        zorder=4,
        label=f"Calibration / Regression Set ($N={len(bench_exp)}$)",
    )
    ax.scatter(
        hold_exp,
        hold_pred,
        s=54,
        marker="D",
        color="#e6550d",
        edgecolor="black",
        linewidth=0.5,
        zorder=5,
        label=f"Untuned Out-of-Sample Holdout ($N={len(hold_exp)}$)",
    )

    # Annotate representative landmarks without overlap
    highlights = {
        "YBa2Cu3O7": (-44, 8),
        "HgBa2Ca2Cu3O8": (-44, 7),
        "LaH10": (-34, -13),
        "La3Ni2O7": (7, -10),
        "MgB2": (-30, 10),
        "Ba0.6K0.4BiO3": (-34, 14),
        "Bi2Sr2CaCu2O8": (7, -10),
        "H3S": (-26, -13),
        "Ba0.6K0.4Fe2As2": (8, -11),
    }
    seen_lbl = set()
    for x, y, lbl in zip(bench_exp + hold_exp, bench_pred + hold_pred, bench_labels + hold_labels):
        if lbl == "La3Ni2O7" and x < 1.0:
            continue
        if lbl in highlights and lbl not in seen_lbl:
            seen_lbl.add(lbl)
            dx, dy = highlights[lbl]
            short = "Hg-1223" if "HgBa2" in lbl else ("Bi-2212" if "Bi2Sr2" in lbl else ("BKBO" if "BiO3" in lbl else ("BaKFe2As2" if "Fe2As2" in lbl else lbl)))
            ax.annotate(
                short,
                xy=(x, y),
                xytext=(dx, dy),
                textcoords="offset points",
                fontsize=7.4,
                color="#222222",
            )

    ax.annotate(
        "6 Negative Controls at (0, 0)\n(Cu, Au, Fe, Amam-La3Ni2O7, La2CuO4, La2NiO4)",
        xy=(1.5, 0.0),
        xytext=(52, 4),
        textcoords="offset points",
        fontsize=7.0,
        arrowprops={"arrowstyle": "->", "lw": 0.6, "color": "#444444"},
    )

    stats_box = (
        f"Combined $N = {int(all_metrics['n_systems'])}$ Systems\n"
        f"False Positive Rate = {all_metrics['false_positive_rate_pct']:.1f}%\n"
        f"Spearman $\\rho = {all_metrics['spearman_rho']:.3f}$\n"
        f"$R^2 = {all_metrics['r2_score']:.3f}$, MAE = {all_metrics['mae_k']:.1f} K"
    )
    ax.text(
        0.04,
        0.74,
        stats_box,
        transform=ax.transAxes,
        fontsize=7.8,
        bbox={"boxstyle": "round,pad=0.35", "facecolor": "#f8f9fa", "edgecolor": "#cccccc"},
    )

    ax.set_xlim(-8, lim)
    ax.set_ylim(-8, lim)
    ax.set_xlabel("Experimental $T_c$ (K)")
    ax.set_ylabel("Predicted $T_c$ (K)")
    ax.set_title("Single-Parameter ($\\alpha_{\\mathrm{WvdM}}=0.00755$) Cross-Family Validation")
    ax.grid(True)
    ax.legend(loc="lower right", frameon=True)
    fig.tight_layout()
    fig.savefig(fig_dir / "fig1_parity_validation.pdf")
    plt.close(fig)

    # ------------------------------------------------------------------
    # 2. Figure 2: (a) La3Ni2O7 Bond-Angle Curve + (b) YBCO Helicity Curve
    # ------------------------------------------------------------------
    curve = scan_la3ni2o7_bond_angle_curve(
        angles_deg=[166.0, 168.0, 170.0, 171.0, 172.0, 174.0, 176.0, 178.0, 179.5, 180.0],
        grid_size=(16, 16, 8),
        sweeps=140,
    )
    angles = [r["apical_angle_deg"] for r in curve]
    tcs = [r["predicted_tc_k"] for r in curve]
    twgs = [r["waveguide_trans_z"] * 100.0 for r in curve]

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(7.1, 3.25))

    color_tc = "#b2182b"
    color_tr = "#2166ac"
    ax1.plot(angles, tcs, "-o", color=color_tc, lw=1.6, ms=4.5, label="Simulated $T_c(\\phi_{\\mathrm{apical}})$")
    ax1.scatter([168.0, 179.5], [0.0, 80.0], marker="*", s=110, color="#1b7837", zorder=6, label="Exp. 0 GPa / 15 GPa")
    ax1.axvline(171.0, color="#666666", ls=":", lw=0.9)
    ax1.text(166.3, 62, "Tilted Amam\n(Radiative Loss)", fontsize=7.2, color="#555555")
    ax1.text(173.0, 72, "Straightened\nI4/mmm", fontsize=7.2, color=color_tc)
    ax1.set_xlabel("Apical Ni–O–Ni Bond Angle $\\phi_{\\mathrm{apical}}$ (deg)")
    ax1.set_ylabel("Critical Temperature $T_c$ (K)", color=color_tc)
    ax1.set_ylim(-4, 96)
    ax1.grid(True)

    ax1_r = ax1.twinx()
    ax1_r.plot(angles, twgs, "--s", color=color_tr, lw=1.1, ms=3.2, alpha=0.8, label="Waveguide $\\mathcal{T}_{\\mathrm{wg}}$ (%)")
    ax1_r.set_ylabel("Waveguide Transmission $\\mathcal{T}_{\\mathrm{wg}}$ (%)", color=color_tr)
    ax1_r.set_ylim(0, 108)
    ax1.set_title("(a) $\\mathrm{La_3Ni_2O_7}$ Bond-Angle Switching")
    ax1.legend(loc="upper left", fontsize=7.2)

    if ybco_sim is not None and ybco_cb is not None:
        t_arr = ybco_sim.temps_k
        ups_arr = ybco_sim.helicity_site_mev
        r_arr = ybco_sim.order_param_r
        ax2.plot(t_arr, ups_arr, "-o", ms=2.6, lw=1.5, color="#1f77b4", label="Sheet Stiffness $\\Upsilon_{xy}^{\\mathrm{site}}(T)$")
        bkt_ref = (2.0 / np.pi) * t_arr * K_B_EV * 1e3 / 1.82
        ax2.plot(t_arr, bkt_ref, "--", lw=1.0, color="#d95f02", label="Bilayer Critical Stiffness Line")
        ax2.axvline(ybco_sim.predicted_tc_k, color="#b2182b", ls=":", lw=1.1, label=f"$T_c = {ybco_sim.predicted_tc_k:.1f}$ K")
        ax2.set_xlabel("Temperature $T$ (K)")
        ax2.set_ylabel("Helicity Modulus $\\Upsilon_{xy}^{\\mathrm{site}}$ (meV)")
        ax2.set_xlim(4, 155)
        ax2.set_ylim(-0.2, max(ups_arr) * 1.15)
        ax2.grid(True)

        ax2_r = ax2.twinx()
        ax2_r.plot(t_arr, r_arr, "-.", color="#7570b3", lw=1.1, alpha=0.8)
        ax2_r.set_ylabel("Kuramoto Order $R(T)$", color="#7570b3")
        ax2_r.set_ylim(0, 1.05)
        ax2.set_title("(b) YBCO Parallel-Tempering Helicity")
        ax2.legend(loc="upper right", fontsize=7.0)

    fig.tight_layout()
    fig.savefig(fig_dir / "fig2_mechanism_and_helicity.pdf")
    plt.close(fig)

    # ------------------------------------------------------------------
    # 3. Figure 3: Curated Non-Traditional Materials Project Candidates
    # ------------------------------------------------------------------
    cand_json = json.loads((REPO_ROOT / "data" / "predicted_candidates_mp.json").read_text(encoding="utf-8"))
    cands = cand_json["candidates"]

    fig, ax = plt.subplots(figsize=(5.4, 3.6))
    palette = {
        "Coaxial-Ring": "#1b9e77",
        "Polar-Slab": "#d95f02",
        "SOC-Locked": "#7570b3",
        "Linear-Bridge": "#666666",
    }
    formulas = [f"{c['formula']} ({c['material_id']})" for c in cands][::-1]
    pred_vals = [c["predicted_tc_k"] for c in cands][::-1]
    tstar_vals = [c["pseudogap_t_star_k"] for c in cands][::-1]
    colors = [palette.get(c["archetype"], "#444444") for c in cands][::-1]

    y_pos = np.arange(len(formulas))
    ax.barh(y_pos, pred_vals, height=0.58, color=colors, edgecolor="black", linewidth=0.5, alpha=0.88, label="Predicted Optimal/Gated $T_c$")
    ax.scatter(tstar_vals, y_pos, marker="D", s=34, color="#222222", zorder=5, label="Single-Pair Scale $T^*$")

    for idx, val in enumerate(pred_vals):
        ax.text(val + 1.5, idx, f"{val:.1f} K", va="center", fontsize=7.6)

    from matplotlib.patches import Patch
    from matplotlib.lines import Line2D
    legend_handles = [
        Patch(facecolor="#1b9e77", edgecolor="black", label="Target 2: Coaxial-Ring"),
        Patch(facecolor="#d95f02", edgecolor="black", label="Target 1: Polar-Slab"),
        Patch(facecolor="#7570b3", edgecolor="black", label="Target 3: SOC-Locked"),
        Patch(facecolor="#666666", edgecolor="black", label="Linear-Bridge"),
        Line2D([0], [0], marker="D", color="w", markerfacecolor="#222222", markersize=5, label="Local Pair Scale $T^*$"),
    ]
    ax.set_yticks(y_pos)
    ax.set_yticklabels(formulas, fontsize=8.0)
    ax.set_xlabel("Temperature Scale (K)")
    ax.set_xlim(0, max(pred_vals) * 1.20)
    ax.set_title("Cu/Ni/Fe-Free & 4f-Free MP Candidates ($E_{\\mathrm{hull}} \\leq 28$ meV/atom)", fontsize=8.8)
    ax.grid(True, axis="x")
    ax.legend(handles=legend_handles, loc="lower right", fontsize=7.3, frameon=True)
    fig.tight_layout()
    fig.savefig(fig_dir / "fig3_mp_candidates.pdf")
    plt.close(fig)

    print("Generated vector figures in:", fig_dir)
    for f in sorted(fig_dir.glob("*.pdf")):
        print(" -", f.name, f"({f.stat().st_size} bytes)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
