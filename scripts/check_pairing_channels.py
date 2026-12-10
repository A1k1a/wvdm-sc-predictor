"""Reproduce conditional checks without reading any transition labels."""
import json
from pathlib import Path

from wvdm_sc.pairing_checks import (
    OMEGA, PERIOD, RADIUS, bond_ring, bridge_geometry, charge_window, phonon_response, ring_ground, vacuum_channel,
)

ROOT = Path(__file__).resolve().parents[1]


def run():
    cif = "examples/cifs/03_YBa2Cu3O7_bilayer_cuprate.cif"
    cell = {line.split()[0]: float(line.split()[1]) for line in (ROOT/cif).read_text().splitlines()
            if line.startswith("_cell_length_")}
    a, b = cell["_cell_length_a"], cell["_cell_length_b"]
    # This fixture is orthorhombic P1 with a planar Cu at (0,0,z).
    sites = {p[1]: tuple(map(float, p[3:6])) for line in (ROOT/cif).read_text().splitlines()
             if (p := line.split()) and p[0] in ("Cu", "O")}
    x, y, z = sites["Cu4"]
    bridges = {}
    for label, axis, span, dx, dy in [("O9", "a", a, .5, 0.), ("O10", "b", b, 0., .5)]:
        ox, oy, oz = sites[label]
        if (ox-x, oy-y) != (dx, dy):
            raise ValueError("Expected a midpoint bridge in the example CIF")
        bridges[axis] = bridge_geometry(span, (oz-z)*cell["_cell_length_c"])
    return dict(bridges=bridges, scope="Conditional checks only. The auxiliary ring is not a YBCO model.",
                geometry=cif, omega_per_s=OMEGA, period_s=PERIOD, radius_m=RADIUS,
                pivot_windows=[charge_window(r) for r in (RADIUS, 10*RADIUS, 100*RADIUS, 1e-10)],
                optical_source="https://infrared.phy.bnl.gov/pdf/homes/cphonons.pdf",
                optical_conditions="Table 2, YBa2Cu3O6.95, 295 K, c-axis optical centers. Scale checks only.",
                phonons=[phonon_response(k) for k in (153, 195, 287, 315, 568)],
                vacuum=[vacuum_channel(d) for d in (a, b)],
                ring_spacing_a=a,
                repulsive_rings=[dict(sites=n, curve=[ring_ground(n, a, j/32) for j in range(33)])
                                 for n in (6, 10, 14, 18, 24)],
                fast_bond_control=dict(units="g^2/(2K), unknown in any material", sites=6,
                                       curve=[bond_ring(6, j/32) for j in range(33)]),
                material_pair_binding_ev=None, material_pair_stiffness_ev=None, material_tc_k=None)


if __name__ == "__main__":
    print(json.dumps(run(), indent=2, allow_nan=False))
