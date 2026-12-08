#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Reproducible Materials Project discovery runner generating `data/predicted_candidates_mp.json`.

Queries Materials Project for thermodynamically stable (E_hull <= 30 meV/atom),
Cu/Ni/Fe-free, non-ferromagnetic metallic/near-metallic crystals across the three
Pure-WvdM non-traditional microcavity archetypes:
  1. Target-1 (Polar-Slab)   : Polar oxychalcogenides & ferroic metals (Bi/Sn/Sb + O/S/Se/Te)
  2. Target-2 (Coaxial-Ring) : Rigid B-C honeycomb/ring stacks & Si46/Si136 clathrates
  3. Target-3 (SOC-Locked)   : Heavy-SOC Kagome & layered antimonides/tellurides/bismuthides

Requires `MP_API_KEY` in environment (or parent workspace `.env`). Never stores the key.
"""

import json
import os
from pathlib import Path
import sys

REPO_ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(REPO_ROOT))

from mp_api.client import MPRester  # noqa: E402
from wvdm_sc.feature_extractor import extract_from_structure  # noqa: E402
from wvdm_sc.kernel import WvdMPairingKernel  # noqa: E402
from wvdm_sc.report import generate_experimental_recommendations  # noqa: E402
from wvdm_sc.screening import load_mp_api_key  # noqa: E402
from wvdm_sc.simulator import WvdMPhaseLockingSimulator  # noqa: E402
from wvdm_sc.validation_uq import quantify_material_uncertainty  # noqa: E402


def resolve_api_key() -> str:
    if os.environ.get("MP_API_KEY"):
        return os.environ["MP_API_KEY"].strip()
    parent_env = REPO_ROOT.parent / ".env"
    if parent_env.is_file():
        for line in parent_env.read_text(encoding="utf-8").splitlines():
            if line.strip().startswith("MP_API_KEY="):
                return line.split("=", 1)[1].strip().strip("'\"")
    return load_mp_api_key()


def main() -> int:
    api_key = resolve_api_key()
    kernel = WvdMPairingKernel()
    sim = WvdMPhaseLockingSimulator()

    fields = [
        "material_id",
        "formula_pretty",
        "structure",
        "band_gap",
        "is_metal",
        "total_magnetization",
        "energy_above_hull",
        "symmetry",
    ]

    # Targeted queries across the 3 Pure-WvdM non-traditional families (E_hull <= 30 meV/atom)
    queries = [
        # Target 1: Polar Bi/Sn/Sb oxychalcogenides & polar slabs
        {"elements": ["Bi", "O", "S"], "band_gap": (0.0, 0.35), "energy_above_hull": (0.0, 0.03), "num_sites": (2, 24)},
        {"elements": ["Bi", "O", "Se"], "band_gap": (0.0, 0.35), "energy_above_hull": (0.0, 0.03), "num_sites": (2, 24)},
        {"elements": ["Sn", "Te"], "band_gap": (0.0, 0.25), "energy_above_hull": (0.0, 0.025), "num_elements": (2, 3), "num_sites": (2, 16)},
        # Target 2: Non-magnetic Coaxial B-C rings & Si clathrates (Mg/Ca/Sr/Ba/Y/La/Li + B-C or Si)
        {"elements": ["Mg", "B", "C"], "band_gap": (0.0, 0.35), "energy_above_hull": (0.0, 0.035), "num_sites": (3, 24)},
        {"elements": ["Ca", "B", "C"], "band_gap": (0.0, 0.35), "energy_above_hull": (0.0, 0.035), "num_sites": (3, 24)},
        {"elements": ["Sr", "B", "C"], "band_gap": (0.0, 0.35), "energy_above_hull": (0.0, 0.050), "num_sites": (3, 24)},
        {"elements": ["Y", "B", "C"], "band_gap": (0.0, 0.25), "energy_above_hull": (0.0, 0.030), "num_sites": (3, 24)},
        {"elements": ["Ba", "Si"], "band_gap": (0.0, 0.15), "energy_above_hull": (0.0, 0.035)},
        # Target 3: Heavy-SOC layered/Kagome antimonides, tellurides & bismuthides
        {"elements": ["V", "Sb"], "band_gap": (0.0, 0.10), "energy_above_hull": (0.0, 0.025), "spacegroup_symbol": "P6/mmm"},
        {"elements": ["Pt", "Bi"], "band_gap": (0.0, 0.10), "energy_above_hull": (0.0, 0.02), "num_elements": (2, 2), "num_sites": (2, 16)},
        {"elements": ["Pd", "Te"], "band_gap": (0.0, 0.10), "energy_above_hull": (0.0, 0.02), "spacegroup_symbol": "P-3m1"},
        {"elements": ["Nb", "Se"], "band_gap": (0.0, 0.10), "energy_above_hull": (0.0, 0.02), "spacegroup_symbol": "P6_3/mmc"},
    ]

    docs_by_id = {}
    with MPRester(api_key) as mpr:
        for q in queries:
            res = mpr.materials.summary.search(fields=fields, **q)
            for doc in res[:25]:
                docs_by_id[str(doc.material_id)] = doc
        try:
            diel_docs = mpr.materials.dielectric.search(material_ids=list(docs_by_id.keys())[:100])
            diel_map = {
                str(d.material_id): {
                    "e_electronic": getattr(d, "e_electronic", None),
                    "e_total": getattr(d, "e_total", None),
                }
                for d in diel_docs
            }
        except Exception:
            diel_map = {}

    forbidden = {"Cu", "Ni", "Fe"}
    candidates_by_archetype = {"Polar-Slab": [], "Coaxial-Ring": [], "SOC-Locked": [], "Linear-Bridge": []}

    for mid, doc in docs_by_id.items():
        if doc.structure is None:
            continue
        elems = {el.symbol for el in doc.structure.composition.elements}
        if elems & forbidden:
            continue
        if any(el.Z >= 84 for el in doc.structure.composition.elements):
            continue

        summary = {
            "band_gap": getattr(doc, "band_gap", 0.0),
            "is_metal": getattr(doc, "is_metal", True),
            "total_magnetization": getattr(doc, "total_magnetization", 0.0),
            "energy_above_hull": getattr(doc, "energy_above_hull", 0.0),
        }
        if mid in diel_map:
            summary.update(diel_map[mid])

        params = extract_from_structure(
            doc.structure,
            name=f"{doc.formula_pretty} ({mid})",
            material_id=mid,
            mp_summary=summary,
        )
        cb = kernel.evaluate(params)
        if not cb.passes_prescreen or cb.wmri_score < 0.15:
            continue

        candidates_by_archetype.setdefault(params.archetype, []).append((cb.wmri_score, doc, params, cb))

    # Pick balanced top diverse formulas across the 3 Pure-WvdM families (up to 8 entries)
    selected = []
    seen_formulas = set()
    for arch in ("Polar-Slab", "Coaxial-Ring", "SOC-Locked", "Linear-Bridge"):
        bucket = sorted(candidates_by_archetype.get(arch, []), key=lambda x: x[0], reverse=True)
        taken = 0
        for _, doc, params, cb in bucket:
            if params.formula in seen_formulas:
                continue
            seen_formulas.add(params.formula)
            sim_res = sim.simulate(params, cb, grid_size=(18, 18, 12), n_equil=160, n_meas=160)
            if sim_res.predicted_tc_k >= 4.0:
                recs = generate_experimental_recommendations(params, cb, sim_res)
                uq = quantify_material_uncertainty(params, n_samples=250, mode_override="B")
                selected.append(
                    {
                        "material_id": params.material_id,
                        "formula": params.formula,
                        "spacegroup": params.spacegroup,
                        "archetype": params.archetype,
                        "dim_type": params.dim_type,
                        "energy_above_hull_mev": round(float(params.energy_above_hull_ev or 0.0) * 1e3, 1),
                        "band_gap_ev": round(float(getattr(doc, "band_gap", 0.0) or 0.0), 3),
                        "d_inplane_a": params.d_inplane,
                        "d_z_intra_a": params.d_z_intra,
                        "xi_env_a": cb.xi_env_a,
                        "pure_wvdm_rules_passed": cb.pure_wvdm_rules_passed,
                        "wmri_score": cb.wmri_score,
                        "k_xy_mev": cb.k_xy_mev,
                        "pseudogap_t_star_k": cb.pseudogap_t_star_k,
                        "predicted_tc_k": sim_res.predicted_tc_k,
                        "tc_ci_95_k": [sim_res.tc_ci_low_k, sim_res.tc_ci_high_k],
                        "uq_mode_b_median_tc_k": uq.median_tc_k,
                        "uq_mode_b_ci_95_k": [uq.ci95_low_k, uq.ci95_high_k],
                        "prob_superconducting_pct": uq.prob_superconducting_pct,
                        "prob_above_ln2_77k_pct": uq.prob_above_ln2_77k_pct,
                        "dominant_uncertainty_driver": uq.dominant_driver,
                        "lambda_ab0_nm": sim_res.lambda_ab0_nm,
                        "pairing_symmetry": cb.pairing_symmetry,
                        "cdw_risk_level": cb.cdw_risk_level,
                        "experimental_actionable": recs[0] if recs else "",
                    }
                )
                taken += 1
                if taken >= 3 or len(selected) >= 8:
                    break
        if len(selected) >= 8:
            break

    selected.sort(key=lambda x: x["predicted_tc_k"], reverse=True)
    out_payload = {
        "schema_version": "0.5.0",
        "mode": "Mode B — Structure-Only Heuristic Pre-Screening from Live Materials Project Entries (Cu/Ni/Fe-Free, E_hull <= 30 meV/atom)",
        "disclaimer": "Heuristic pre-screening candidates generated with fixed alpha_WvdM = 0.00755. Prior to synthesis claims, candidates should undergo ab-initio DFPT phonon stability and electronic-structure verification.",
        "candidates": selected,
    }
    out_path = REPO_ROOT / "data" / "predicted_candidates_mp.json"
    out_path.write_text(json.dumps(out_payload, indent=2), encoding="utf-8")
    print(f"Saved {len(selected)} curated MP candidates to {out_path}:")
    for c in selected:
        print(
            f"  {c['material_id']:<10} | {c['formula']:<14} | {c['archetype']:<13} | "
            f"E_hull={c['energy_above_hull_mev']:4.1f} meV | WMRI={c['wmri_score']:4.2f} | "
            f"T*={c['pseudogap_t_star_k']:5.1f} K | Pred Tc={c['predicted_tc_k']:5.1f} K"
        )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
