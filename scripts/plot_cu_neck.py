"""Render the archived Cu cross-section and orbital-weight comparison."""
import json
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from scipy.interpolate import PchipInterpolator

ROOT = Path(__file__).resolve().parents[1]


def read(name):
    return json.loads((ROOT/"data/cu_paw"/(name+".json")).read_text())


def main():
    base = read("cold20")
    refill = read("tetra36")
    check = read("cold20_projection")
    r = np.array(base["radial_grid_inv_a"])
    e = np.array(base["sixth_band_minus_mu_ev"])-refill["shift_ev"]
    weight = np.array(check["projections"]["sampled_weights"])[0]
    kr = refill["sections"][0]["radii_inv_a"][0]
    q = np.linspace(0, .42, 400)
    fig, axes = plt.subplots(1, 3, figsize=(12, 4.2), layout="constrained")
    colors = ["#006d77", "#b34717", "#405594"]
    ax = axes[0]
    for i, name in enumerate(["Through L", "Offset by 0.04 Å⁻¹"]):
        ax.plot(q, PchipInterpolator(r, e[i,0])(q), color=colors[i], lw=2, label=name)
    ax.axhline(0, color="#666", lw=1)
    ax.set(title="Sixth band near L", ylabel="Energy relative to filling (eV)", xlabel="In-plane distance (Å⁻¹)")
    ax.legend(frameon=False)
    ax = axes[1]
    for j, name in [(1,"4p"),(2,"3d"),(0,"4s")]:
        ax.plot(q, 100*PchipInterpolator(r, weight[:, j])(q), color=colors[j-1], lw=2, label=name)
    ax.axvline(kr, ls=":", color="#555")
    ax.text(kr-.01, 97, "Orbit", ha="right", va="top")
    ax.set(title="Cu orbital projections", ylabel="Projected weight (%)", xlabel="In-plane distance (Å⁻¹)")
    ax.legend(frameon=False, loc="center right")
    ax = axes[2]
    values = [check["experiment"]["frequency_t"], read("tetra28")["sections"][0]["frequency_t"],
              refill["sections"][0]["frequency_t"]]
    ax.bar(["Experiment","28³","36³"], np.array(values)/1000, color=["#555",colors[0],colors[0]],width=.6)
    for i, val in enumerate(values):
        ax.text(i, val/1000+.05, f"{val/1000:.3f}", ha="center")
    ax.set(title="Neck orbit for B ∥ [111]", ylabel="Oscillation frequency (kT)", ylim=(0,3))
    for ax in axes:
        ax.spines[["right","top"]].set_visible(False)
    fig.suptitle("Copper at a = 3.603 Å    /    PBE and PAW, fixed 20³ density", fontsize=14)
    fig.savefig(ROOT/"docs/cu_neck.png", dpi=180)


if __name__ == "__main__":
    main()
