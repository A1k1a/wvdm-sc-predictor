"""Reduce independent cluster scans and evaluate the exterior scalar transfer."""
import argparse
import json
from pathlib import Path

import numpy as np
from scipy import constants as c

from scripts.lco_bridge import A, EV
from wvdm_sc.bridge_response import displacement_scan
from wvdm_sc.scalar_response import radial_change, monopole_power_per_coulomb_squared


def exterior(energy_mev):
    core = c.hbar/(2*c.m_e*c.c)
    r = A*c.angstrom/2
    e = energy_mev/1000
    result = dict(energy_mev=energy_mev, illustrative_core_m=core, radius_m=r,
                  outgoing_w_per_peak_coulomb_squared=monopole_power_per_coulomb_squared(e, core))
    for order, key in enumerate(("monopole", "dipole")):
        change = radial_change(order, e, core, r)
        result[key+"_fractional_change"] = [change.real, change.imag]
    return result


def reduce_scan(rows):
    rows = sorted(({"field_v_a": 0.0, **row} for row in rows), key=lambda row: row["u_a"])
    u = np.array([r["u_a"] for r in rows])
    if len(rows) != 5 or u[3] <= 0 or not np.allclose(u, u[3]*np.arange(-2, 3), atol=0, rtol=1e-14):
        raise ValueError("Need five equally spaced signed displacements centered at zero")
    if any(r.get("field_v_a", 0) for r in rows):
        raise ValueError("Displacement scan requires zero applied field")
    for key in ("region", "basis", "shells", "tol", "pyscf", "nao"):
        if len({r[key] for r in rows}) != 1:
            raise ValueError("Mixed settings for "+key)
    if len({r.get("gradient_tol") for r in rows}) != 1:
        raise ValueError("Mixed gradient tolerances")
    energies = np.array([r["energy_hartree"] for r in rows])
    hopping = np.array([r["hopping_ev"] for r in rows])
    z = np.array([r["z_lr_a"] for r in rows])
    estimates = displacement_scan(float(u[3]), (energies-energies[2])*EV, hopping)
    for i, result in zip((2, 1), estimates):
        result.update(dz_lr_du=float((z[2+i]-z[2-i])/(2*u[2+i])),
                      z_even_a=float((z[2+i]+z[2-i])/2),
                      delta_t_even_mev=float(1000*((hopping[2+i]+hopping[2-i])/2-hopping[2])))
    # NU01–02, SC07. Positive clamped curvature is necessary only.
    return dict(samples=rows, derivatives=estimates,
                positive_at_both_steps=all(r["stiffness_ev_a2"] > 0 for r in estimates))


def field_scan(rows):
    """Mixed central difference with independent mirror residuals at four corners."""
    for key in ("region", "basis", "shells", "tol", "pyscf", "nao"):
        if len({r[key] for r in rows}) != 1:
            raise ValueError("Mixed settings for "+key)
    if len({row.get("gradient_tol") for row in rows}) != 1:
        raise ValueError("Mixed gradient tolerances")
    if len(rows) != 4 or not all(np.isfinite(r[k]) for r in rows
                                 for k in ("u_a", "field_v_a", "hopping_ev")):
        raise ValueError("Need four finite field samples")
    by_corner = {(r["u_a"], r["field_v_a"]): r["hopping_ev"] for r in rows}
    u, field = abs(rows[0]["u_a"]), abs(rows[0]["field_v_a"])
    if not u or not field or set(by_corner) != {
            (i*u, j*field) for i in (-1, 1) for j in (-1, 1)}:
        raise ValueError("Need the four signed displacement/field corners")
    mixed = sum(i*j*by_corner[i*u, j*field] for i in (-1, 1) for j in (-1, 1))/(4*u*field)
    mirror = max(abs(by_corner[u,f]-by_corner[-u,-f]) for f in (-field,field))
    return dict(samples=sorted(rows, key=lambda r: (r["u_a"], r["field_v_a"])),
                step_a=u, field_v_a=field, gradient_tol=rows[0].get("gradient_tol"),
                dt_du_dfield_ev_per_v=mixed,
                mirror_residual_ev=mirror)


def report(scans, fields):
    return dict(scope="Single clamped bridge O in tetragonal La2CuO4 geometry, "
                "embedded Cu2O or Cu2OLa4, broken-symmetry UHF.",
                geometry_source="https://arxiv.org/pdf/2010.10553",
                energy_reference="https://arxiv.org/pdf/1402.4680v2",
                scans=[reduce_scan(rows) for rows in scans],
                field_scans=[field_scan(rows) for rows in fields],
                exterior=[exterior(e) for e in (32, 64, 160)],
                core_polarizability=None, wvdm_hopping_correction_ev=None,
                bulk_pair_binding_ev=None, tc_k=None)


if __name__ == "__main__":
    from scripts.run_lco_scan import cases, case_name

    parser = argparse.ArgumentParser()
    parser.add_argument("directory", type=Path)
    args = parser.parse_args()
    zero, finite = {}, {}
    for case in cases():
        region, shells, basis, u, field, tol, gradient_tol = case
        path = args.directory/(case_name(case)+".json")
        row = json.loads(path.read_text())
        observed = (row["region"], row["shells"], row["basis"], row["u_a"],
                    row.get("field_v_a", 0), row["tol"], row.get("gradient_tol"))
        if observed != case:
            raise ValueError(f"Settings differ in {path}")
        if field:
            finite.setdefault((abs(field), gradient_tol), []).append(row)
        else:
            zero.setdefault((region, shells, basis), []).append(row)
    print(json.dumps(report(zero.values(), finite.values()), indent=2, allow_nan=False))
