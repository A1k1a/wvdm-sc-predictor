"""Render two finite rings with the same ground-state period and different binding."""
import json
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parents[1]


def main():
    data = json.loads((ROOT/"data/pairing_channels.json").read_text())
    rows = data["repulsive_rings"][0]["curve"]
    other = data["fast_bond_control"]["curve"]
    flux = [r["flux_over_h_e"] for r in rows]
    fig, (left, right) = plt.subplots(1, 2, figsize=(10, 4.4), layout="constrained")
    for key, label, color in [("singlet_ev", "Singlet", "#3276a5"),
                              ("triplet_ev", "Triplet", "#ba5927")]:
        left.plot(flux, [r[key] for r in rows], "--", label=label, color=color)
    left.plot(flux, [r["ground_ev"] for r in rows], lw=2.5, color="#172536", label="Lower energy")
    left.set(title="Repulsion only", ylabel="Energy above free threshold (eV)")
    right.plot(flux, [r["ground"] for r in other], lw=2.5, color="#00776b", label="Mobile pair")
    right.axhline(-4, ls=":", color="#172536", label="Two separated electrons")
    right.axhline(-6, ls="--", color="#ba5927", label="Distinct-site minimum")
    right.set(title="Induced bond interaction alone", ylabel="Energy in units of g²/(2K)")
    for ax in (left, right):
        ax.set_xticks(np.arange(5)/4)
        ax.set_xlabel("Flux in units of h/e")
        ax.spines[["top", "right"]].set_visible(False)
        ax.legend(frameon=False, loc="upper center", bbox_to_anchor=(.5, -.2), ncol=2)
    fig.suptitle("Two six-site rings with the same half-flux period", fontsize=15)
    fig.savefig(ROOT/"docs/pairing_rings.png", dpi=180)


if __name__ == "__main__":
    main()
