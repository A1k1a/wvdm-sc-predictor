"""Recompute exchange diagnostics from Wagner and Abbamonte, arXiv v2."""
import json

from wvdm_sc.bridge_response import pole_fraction


def report():
    rows = []
    # Central values and quoted last-digit uncertainties, Tables I and II.
    for name, j, dj, w, dw, gamma, dg, pbe, hybrid in (
        ("La2CuO4", 160, 13, 32, 1, -0.12, 0.01, 30.1, 30.3),
        ("CaCuO2", 140, 20, 13, 1, -1.8, 0.1, -5.7, -6.5),
    ):
        rows.append(dict(
            material=name, exchange_mev=[j, dj], phonon_mev=[w, dw],
            gamma=[gamma, dg], signed_pbe_mev=pbe, signed_pbe0_mev=hybrid,
            exchange_02_mev=2*w*gamma,
            exchange_02_corner_range_mev=[2*(w+dw)*(gamma-dg), 2*(w-dw)*(gamma+dg)],
            two_phonon_fraction_at_imaginary_J=pole_fraction(2*w, j),
            fraction_corner_range=[pole_fraction(2*(w-dw), j+dj),
                                   pole_fraction(2*(w+dw), j-dj)],
            hopping_curvature_ev_a2=None, local_pair_transfer_mev=None,
            wvdm_correction_mev=None, tc_k=None))
    return dict(source="https://arxiv.org/pdf/1402.4680v2",
                scope="Tables I-II and Eq. 7, undoped AFM Gamma oxygen buckling, paper B1g label. "
                      "FN-DMC central values and quoted errors. Negative DFT entries flag instability. "
                      "Corner ranges are sensitivity checks. Exchange only.",
                rows=rows)


if __name__ == "__main__":
    print(json.dumps(report(), indent=2, allow_nan=False))
