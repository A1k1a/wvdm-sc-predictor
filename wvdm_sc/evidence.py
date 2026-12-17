"""Traceable partial material inputs, isolated from empirical predictors and labels."""
import json
import math
from urllib.parse import urlparse

from scipy import constants as c

from pathlib import Path
from .physics import orbit_geometry

SHEET_FIELDS = {
    "screened_block": {"block_ev", "lambda_ep", "log_phonon_mev", "mu_static", "valence_ev"},
    "three_sheet": {"n1_per_ev", "n2_per_ev", "n3_per_ev", "v11_ev", "v12_ev", "v13_ev", "v22_ev", "v23_ev", "v33_ev"},
    "screened_two_sheet": {"e11_mev", "e12_mev", "e22_mev", "lambda_11", "lambda_22", "lambda_cross", "mu_11", "mu_22", "mu_cross", "n1_per_ev", "n2_per_ev"},
    "sheet_widths": {"halfwidth1_ev", "halfwidth2_ev"},
    "two_sheet": {"n1_per_ev", "n2_per_ev", "v11_ev", "v12_ev", "v22_ev"},
    "screened_width": {"bandwidth_ev", "mu_static", "pressure_gpa"},
}

CONTROL_FIELDS = {
    "rigid_band_estimate": {"lambda_upper_estimate", "holes_per_fe"},
    "valence_cell": {"valence_per_formula", "volume_a3_per_formula"},
    "bkbo_dfpt": {"lambda_ep", "log_phonon_k"},
    "bkbo_gwpt": {"lambda_ep", "log_phonon_k"},
    "published_rpa": {"lambda_ep", "log_phonon_mev", "mu_static"},
}

FIELDS = {
    **CONTROL_FIELDS,
    "total_coupling": {"lambda_ep"},
    **SHEET_FIELDS,
    "oscillations": {"frequency_t", "mass_me", "mass_error_me", "published_ef_mev"},
    "band_structure": {"a_angstrom", "c_over_a", "dos_sigma_light_per_ev",
                       "dos_sigma_heavy_per_ev", "dos_pi_per_ev", "plasma_ab_ev", "plasma_c_ev"},
    "optical_fit": {"background_ab", "background_c", "extended_drude_background_ab",
                    "extended_drude_background_c"},
    "phonons": {"lambda_ep", "log_phonon_mev"},
    "off_pressure_phonons": {"lambda_ep", "log_phonon_mev", "pressure_gpa"},
    "nickelate_reference": {"plasma_ab_squared_ev2", "plasma_c_squared_ev2"},
    "nearby_sample": {"chain_mode_mev"},
}
REFERENCE_ONLY = {"rigid_band_estimate", "optical_fit", "nearby_sample", "nickelate_reference", "off_pressure_phonons"}


def _numbers(values, expected):
    if not isinstance(values, dict) or set(values) != expected:
        raise ValueError(f"Expected exactly {sorted(expected)}")
    for key, v in values.items():
        if type(v) not in (int, float) or not math.isfinite(v) or v <= 0:
            raise ValueError(f"Invalid positive quantity {key}")


def _orbit(row):
    if not isinstance(row, dict) or not isinstance(row.get("orbit"), str) or not row["orbit"].strip():
        raise ValueError("Missing orbit identifier")
    _numbers({k: v for k, v in row.items() if k != "orbit"}, FIELDS["oscillations"])
    geometry = orbit_geometry(row["frequency_t"])
    # Optional parabolic comparison only. No energy or mass enters geometry.
    # In eV the elementary charge cancels. Published EF is a check only.
    ef = c.hbar * row["frequency_t"] / (row["mass_me"] * c.m_e)
    return dict(orbit=row["orbit"], derived_ef_mev=ef * 1000,
                kf_inv_angstrom=geometry["equivalent_radius_inv_angstrom"], **geometry)


def _derive(kind, values):
    if kind == "oscillations":
        if not isinstance(values, list) or not values:
            raise ValueError("Expected orbit rows")
        rows = [_orbit(v) for v in values]
        if len({r["orbit"] for r in rows}) != len(rows):
            raise ValueError("Duplicate orbit")
        return rows
    _numbers(values, FIELDS[kind])
    if kind in CONTROL_FIELDS or kind in REFERENCE_ONLY or kind in SHEET_FIELDS or kind == "total_coupling":
        return None
    if kind == "phonons":
        return {"log_phonon_ev": values["log_phonon_mev"] / 1000}
    dos = sum(values[k] for k in sorted(FIELDS[kind]) if k.startswith("dos_"))
    return dict(dos_per_ev_per_spin_per_formula=dos,
                c_angstrom=values["a_angstrom"] * values["c_over_a"],
                normal_drude_weight_ab_over_c=(values["plasma_ab_ev"] / values["plasma_c_ev"])**2)


# Evidence categories are requirements for future work. The current schema
# cannot certify any of these from a normal-state record or a target label.
REQUIRED = ("stable_charged_solution", "conserved_internal_response",
            "matched_pair_binding", "charged_pair_transport",
            "thermodynamic_stiffness")


def registry_path():
    local = Path(__file__).resolve().parent
    packaged = local / "data" / "independent_inputs.json"
    if packaged.is_file():
        return packaged
    if (local.parent / "pyproject.toml").is_file():
        return local.parent / "data" / packaged.name
    raise FileNotFoundError("Missing packaged independent inputs")


def inventory(data=None):
    if data is None:
        data = json.loads(registry_path().read_text(encoding="utf-8"))
    if not isinstance(data, dict) or set(data) != {"schema", "systems", "records"} or data["schema"] != 1:
        raise ValueError("Unknown material registry schema")
    systems = data["systems"]
    if not isinstance(systems, list) or not systems or not all(isinstance(s, str) and s.strip() for s in systems):
        raise ValueError("Expected nonempty material identifiers")
    if len(set(systems)) != len(systems) or not isinstance(data["records"], list):
        raise ValueError("Duplicate material or invalid records")
    rows = {s: dict(status="missing", evidence=[], material_tc_k=None) for s in systems}
    seen = set()
    labels = {"system", "kind", "source", "locator", "conditions", "limitations", "uncertainty"}
    for r in data["records"]:
        if not isinstance(r, dict) or set(r) != labels | {"values"} or not all(
                isinstance(r[k], str) and r[k].strip() for k in labels):
            raise ValueError("Incomplete provenance or unexpected field")
        link = urlparse(r["source"])
        kind = r["kind"]
        key = (r["system"], kind, r["source"], r["locator"], r["conditions"])
        if (link.scheme != "https" or not link.netloc or kind not in FIELDS
                or r["system"] not in rows or key in seen):
            raise ValueError(f"Invalid or duplicate source record {key}")
        seen.add(key)
        row = rows[r["system"]]
        derived = _derive(kind, r["values"])
        role = "reference_only" if kind in REFERENCE_ONLY else "partial"
        row["evidence"].append(dict(**r, role=role, derived=derived))
        if row["status"] != "partial":
            row["status"] = role
    counts = {status: sum(row["status"] == status for row in rows.values())
              for status in ("partial", "reference_only", "missing")}
    return dict(coverage=counts, material_predictions=sum(r["material_tc_k"] is not None for r in rows.values()),
                unmet_requirements=REQUIRED,
                limitation="No independently established material-specific bare XY couplings or pairing criterion.",
                systems=rows)
