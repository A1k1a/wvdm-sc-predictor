"""Show clamped oxygen energies and hoppings at matching numerical settings."""
import json
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

from scipy.constants import physical_constants


def main():
    root = Path(__file__).resolve().parents[1]
    report = json.loads((root/"data/lco_response.json").read_text())
    ev = physical_constants["Hartree energy in eV"][0]
    fig, axes = plt.subplots(1, 2, figsize=(8.8, 3.9), constrained_layout=True)
    for group in report["scans"]:
        rows = group["samples"]
        if rows[0]["shells"] != 2 or rows[0]["basis"] != "def2-svp":
            continue
        u = np.array([r["u_a"] for r in rows])
        center = np.flatnonzero(u == 0).item()
        label, color, marker = (("Four quantum La neighbors", "#973a22", "s")
                                if rows[0]["region"] == "lanthanum" else
                                ("Point-charge La neighbors", "#206586", "o"))
        for ax, key, scale in zip(axes, ("energy_hartree", "hopping_ev"), (ev*1000, 1000)):
            values = np.array([r[key] for r in rows])
            ax.plot(u, (values-values[center])*scale, marker=marker, color=color, label=label)
    for ax, ylabel in zip(axes, ("Energy change (meV)", "Cu–Cu hopping change (meV)")):
        ax.axhline(0, color="0.65", lw=.7, zorder=0)
        ax.set(xlabel="Bridge oxygen displacement (Å)", ylabel=ylabel,
               xticks=[-.08, -.04, 0, .04, .08])
        ax.spines[["top", "right"]].set_visible(False)
    axes[0].legend(frameon=False, fontsize=9)
    fig.savefig(root/"docs/lco_bridge.png", dpi=170)
    plt.close(fig)


if __name__ == "__main__":
    main()
