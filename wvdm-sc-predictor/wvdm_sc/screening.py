"""Element-Agnostic Pure-WvdM Materials Project High-Throughput Discovery Pipeline.

Implements the paradigm shift from `new.md`:
Eliminates traditional 3d-transition-metal (Cu/Ni/Fe) prejudice and searches across
Materials Project for the 3 Pure-WvdM Non-Traditional Superconductor Archetypes:
  - 'polar'   : Target 1 — Dual-mode Polar / Hyper-Dielectric Metals & Oxychalcogenides
  - 'coaxial' : Target 2 — Coaxial pi-Flux B/C/N/Si Aromatic Stacks & Rigid Clathrates
  - 'soc'     : Target 3 — Spin-Momentum-Locked Heavy Dirac/Weyl/Kagome Tellurides & Antimonides
  - 'all'     : Unified scan across all 3 Pure-WvdM targets + collinear M-X-M waveguides

Automatically merges MP `dielectric` (`e_electronic`, `e_total`) documents when available
and applies the E_hull <= 30-50 meV/atom & CDW competing-phase stability gate.
"""

import os
from pathlib import Path
from typing import Any, Dict, List, Optional

from .feature_extractor import extract_from_structure
from .kernel import WvdMPairingKernel
from .models import CrystalMicrocavityParams, DiagnosticReport
from .report import build_diagnostic_report
from .simulator import WvdMPhaseLockingSimulator


def load_mp_api_key(explicit_key: Optional[str] = None) -> str:
    """Load MP_API_KEY from explicit arg, environment variable, or local .env."""
    if explicit_key:
        return explicit_key.strip()
    env_key = os.environ.get("MP_API_KEY", "").strip()
    if env_key:
        return env_key

    candidates = [
        Path.cwd() / ".env",
        Path(__file__).resolve().parent.parent / ".env",
    ]
    for env_path in candidates:
        if env_path.is_file():
            for line in env_path.read_text(encoding="utf-8").splitlines():
                line = line.strip()
                if line and not line.startswith("#") and "=" in line:
                    k, v = line.split("=", 1)
                    if k.strip() == "MP_API_KEY":
                        val = v.strip().strip("'\"")
                        if val and "your_" not in val:
                            return val

    raise RuntimeError(
        "MP_API_KEY not found. Export MP_API_KEY=<key> or create a .env file from .env.example."
    )


class MaterialsProjectScreener:
    """Element-agnostic Materials Project discovery & WvdM evaluation engine."""

    SUMMARY_FIELDS = [
        "material_id",
        "formula_pretty",
        "structure",
        "band_gap",
        "is_metal",
        "total_magnetization",
        "energy_above_hull",
        "symmetry",
    ]

    def __init__(
        self,
        api_key: Optional[str] = None,
        device: Optional[str] = None,
    ):
        self.api_key = load_mp_api_key(api_key)
        self.kernel = WvdMPairingKernel()
        self.simulator = WvdMPhaseLockingSimulator(device=device)

    def _fetch_dielectric_map(self, mpr: Any, material_ids: List[str]) -> Dict[str, Dict[str, Any]]:
        """Batch-fetch DFPT electronic & total dielectric tensors when present in MP."""
        diel_map: Dict[str, Dict[str, Any]] = {}
        if not material_ids:
            return diel_map
        try:
            diel_docs = mpr.materials.dielectric.search(material_ids=material_ids)
            for d in diel_docs:
                mid = str(d.material_id)
                diel_map[mid] = {
                    "e_electronic": getattr(d, "e_electronic", None),
                    "e_total": getattr(d, "e_total", None),
                }
        except Exception:
            pass
        return diel_map

    def fetch_by_material_ids(
        self, material_ids: List[str]
    ) -> List[CrystalMicrocavityParams]:
        from mp_api.client import MPRester

        extracted: List[CrystalMicrocavityParams] = []
        with MPRester(self.api_key) as mpr:
            docs = mpr.materials.summary.search(
                material_ids=material_ids,
                fields=self.SUMMARY_FIELDS,
            )
            diel_map = self._fetch_dielectric_map(mpr, [str(d.material_id) for d in docs])
            for doc in docs:
                mat_id = str(doc.material_id)
                summary_dict: Dict[str, Any] = {
                    "band_gap": getattr(doc, "band_gap", 0.0),
                    "is_metal": getattr(doc, "is_metal", True),
                    "total_magnetization": getattr(doc, "total_magnetization", 0.0),
                    "energy_above_hull": getattr(doc, "energy_above_hull", None),
                }
                if mat_id in diel_map:
                    summary_dict.update(diel_map[mat_id])
                params = extract_from_structure(
                    doc.structure,
                    name=f"{doc.formula_pretty} ({mat_id})",
                    material_id=mat_id,
                    mp_summary=summary_dict,
                )
                extracted.append(params)
        return extracted

    def screen_pure_wvdm_candidates(
        self,
        target_mode: str = "all",
        elements: Optional[List[str]] = None,
        spacegroup_symbol: Optional[str] = None,
        band_gap_max: float = 0.25,
        e_hull_max: float = 0.04,
        max_candidates: int = 10,
        wmri_threshold: float = 0.75,
        exclude_3d_cu_ni_fe: bool = False,
    ) -> List[DiagnosticReport]:
        """Scan Materials Project across Pure-WvdM non-traditional or custom scopes."""
        from mp_api.client import MPRester

        # Build element-agnostic query batches tailored to Pure-WvdM 3 native targets
        query_specs: List[Dict[str, Any]] = []
        base_filter: Dict[str, Any] = {
            "band_gap": (0.0, band_gap_max),
            "energy_above_hull": (0.0, e_hull_max),
            "num_sites": (2, 24),
            "fields": self.SUMMARY_FIELDS,
        }
        if spacegroup_symbol:
            base_filter["spacegroup_symbol"] = spacegroup_symbol

        if elements:
            q = dict(base_filter)
            q["elements"] = elements
            query_specs.append(q)
        else:
            modes = ["polar", "coaxial", "soc"] if target_mode == "all" else [target_mode]
            for m in modes:
                if m == "polar":
                    # Target 1: Polar / Hyper-dielectric oxychalcogenides & ferroic metals (Bi/Sn/Sb + S/Se/O)
                    for pair in (["Bi", "S"], ["Bi", "Se"], ["Sn", "Te"]):
                        q = dict(base_filter)
                        q["elements"] = pair
                        if not spacegroup_symbol:
                            q["spacegroup_symbol"] = "P4/nmm" if "Bi" in pair else "Fm-3m"
                        query_specs.append(q)
                elif m == "coaxial":
                    # Target 2: Coaxial B-C-Si aromatic stacks & clathrate frameworks
                    for sg in ([spacegroup_symbol] if spacegroup_symbol else ["P6/mmm", "I4/mmm", "Pm-3n"]):
                        for el in (["B", "C"], ["C"], ["Si"]):
                            q = dict(base_filter)
                            q["elements"] = el
                            q["num_elements"] = (2, 3)
                            q["spacegroup_symbol"] = sg
                            query_specs.append(q)
                elif m == "soc":
                    # Target 3: Spin-momentum-locked Kagome & heavy telluride/antimonide cavities
                    for sg in ([spacegroup_symbol] if spacegroup_symbol else ["P6/mmm", "P-3m1"]):
                        for el in (["Sb"], ["Te"], ["Bi"]):
                            q = dict(base_filter)
                            q["elements"] = el
                            q["num_elements"] = (2, 3)
                            q["spacegroup_symbol"] = sg
                            query_specs.append(q)
                elif m == "classic":
                    q = dict(base_filter)
                    if not spacegroup_symbol:
                        q["spacegroup_symbol"] = "I4/mmm"
                    query_specs.append(q)

        raw_docs_by_id: Dict[str, Any] = {}
        with MPRester(self.api_key) as mpr:
            for q in query_specs:
                docs = mpr.materials.summary.search(**q)
                for d in docs[:40]:
                    raw_docs_by_id[str(d.material_id)] = d
            diel_map = self._fetch_dielectric_map(mpr, list(raw_docs_by_id.keys())[:120])

        excluded_set = {"Cu", "Ni", "Fe"} if exclude_3d_cu_ni_fe else set()
        scored = []
        for mat_id, doc in raw_docs_by_id.items():
            if doc.structure is None:
                continue
            comp_syms = {el.symbol for el in doc.structure.composition.elements}
            if excluded_set and (comp_syms & excluded_set):
                continue
            # Skip radioactive actinides
            if any(el.Z >= 84 for el in doc.structure.composition.elements):
                continue

            summary_dict = {
                "band_gap": getattr(doc, "band_gap", 0.0),
                "is_metal": getattr(doc, "is_metal", True),
                "total_magnetization": getattr(doc, "total_magnetization", 0.0),
                "energy_above_hull": getattr(doc, "energy_above_hull", None),
            }
            if mat_id in diel_map:
                summary_dict.update(diel_map[mat_id])

            params = extract_from_structure(
                doc.structure,
                name=f"{doc.formula_pretty} ({mat_id})",
                material_id=mat_id,
                mp_summary=summary_dict,
            )
            cb = self.kernel.evaluate(params)
            # Rank by Pure-WvdM rules + WMRI + single-pair cavity potential T*
            rank_key = (cb.pure_wvdm_rules_passed, cb.wmri_score, cb.pseudogap_t_star_k)
            if cb.wmri_score >= wmri_threshold or cb.pure_wvdm_rules_passed >= 3:
                scored.append((rank_key, params, cb))

        scored.sort(key=lambda item: item[0], reverse=True)
        reports: List[DiagnosticReport] = []
        for _, params, cb in scored[:max_candidates]:
            sim = self.simulator.simulate(params, cb, grid_size=(20, 20, 8), n_equil=160, n_meas=160)
            reports.append(build_diagnostic_report(params, cb, sim))

        reports.sort(
            key=lambda r: (
                r.simulation.predicted_tc_k,
                r.coupling.pure_wvdm_rules_passed,
                r.coupling.wmri_score,
            ),
            reverse=True,
        )
        return reports
