"""Energy differences and twist response, independent of a microscopic dispersion.

The caller supplies energies from a specified model. No microscopic field
equations, phase Hamiltonian, or transition criterion are assumed here.
"""
import math


def _finite(value, name):
    if type(value) not in (int, float) or not math.isfinite(value):
        raise ValueError(f"{name} must be a finite number")
    return float(value)


def binding(separated_ev, paired_ev):
    """Compare two states at fixed particle number and common energy reference."""
    return {"binding_ev": _finite(separated_ev, "separated_ev") - _finite(paired_ev, "paired_ev")}


def twist_response(axis, reference_ev, equivalent_links, steps):
    """Central differences per affected link for a uniform per-link twist.

    The angle is a displacement from the chosen reference configuration.
    Report all resolutions and the odd response, without picking a fit window.
    """
    if not isinstance(axis, str) or not axis.strip():
        raise ValueError("Specify the twist direction")
    if type(equivalent_links) is not int or equivalent_links < 1:
        raise ValueError("Provide a positive number of equivalent affected links")
    zero = _finite(reference_ev, "reference_ev")
    if not isinstance(steps, list) or len(steps) < 2:
        raise ValueError("At least two distinct symmetric twist magnitudes are needed to check convergence")
    rows = []
    for step in steps:
        if not isinstance(step, dict) or set(step) != {"rad_per_link", "plus_ev", "minus_ev"}:
            raise ValueError("Each step needs rad_per_link, plus_ev and minus_ev")
        h = _finite(step["rad_per_link"], "rad_per_link")
        if not 0 < h < math.pi or h * h == 0:
            raise ValueError("Use a positive, numerically resolvable twist below pi radians per link")
        plus = _finite(step["plus_ev"], "plus_ev")
        minus = _finite(step["minus_ev"], "minus_ev")
        slope = (plus - minus) / (2 * h * equivalent_links)
        curvature = math.fsum((plus - zero, minus - zero)) / (h * h * equivalent_links)
        rows.append(dict(rad_per_link=h, slope_ev_per_link=_finite(slope, "slope"),
                         curvature_ev_per_link=_finite(curvature, "curvature")))
    if len({r["rad_per_link"] for r in rows}) != len(rows):
        raise ValueError("Twist magnitudes must be distinct")
    return dict(axis=axis, estimates=sorted(rows, key=lambda r: -r["rad_per_link"]))


def evaluate(payload):
    required = {"source", "conditions", "energy_definition", "calculations"}
    if not isinstance(payload, dict) or set(payload) != required:
        raise ValueError(f"Expected exactly {sorted(required)}")
    for name in required - {"calculations"}:
        if not isinstance(payload[name], str) or not payload[name].strip():
            raise ValueError(f"Missing {name}")
    jobs = payload["calculations"]
    if not isinstance(jobs, dict) or not jobs or not set(jobs) <= {"binding", "twists"}:
        raise ValueError("Supply binding or twists or both")
    results = {}
    if "binding" in jobs:
        pair = jobs["binding"]
        if not isinstance(pair, dict) or set(pair) != {"separated_ev", "paired_ev"}:
            raise ValueError("Binding needs separated_ev and paired_ev")
        results["binding"] = binding(**pair)
    if "twists" in jobs:
        twists = jobs["twists"]
        if not isinstance(twists, list) or not twists:
            raise ValueError("Supply at least one twist direction")
        estimates = []
        for item in twists:
            if not isinstance(item, dict) or set(item) != {"axis", "reference_ev", "equivalent_links", "steps"}:
                raise ValueError("Expected axis, reference_ev, equivalent_links and steps")
            estimates.append(twist_response(**item))
        if len({v["axis"] for v in estimates}) != len(estimates):
            raise ValueError("Use distinct axis labels")
        results["twists"] = estimates
    return dict(inputs=payload, results=results, material_tc_k=None,
                scope="Conditional response of the supplied energies. Check stationarity, convergence, "
                      "gauge convention and upstream assumptions before interpreting curvature.")
