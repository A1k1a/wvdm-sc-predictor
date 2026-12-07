"""Stage 1: Element-Agnostic Pure-WvdM Crystal Structure & Microcavity Extractor (v0.3).

Removes 3d-transition-metal hindsight bias and automatically classifies any input
CIF / POSCAR / pymatgen.Structure into the native WvdM geometric-electromagnetic
archetypes:
  1. 'Polar-Slab'      : Polar / hyper-dielectric oxychalcogenides & ferroic metals
  2. 'Coaxial-Ring'    : Face-to-face pi-flux B/C/N/Si aromatic stacks & clathrate cages
  3. 'SOC-Locked'      : Heavy-Z (Z >= 49) spin-momentum-locked Kagome / Dirac cavities
  4. 'Linear-Bridge'   : Collinear M-X-M perovskite / layered / hydride waveguides
  5. 'Unbridged-Metal' : Simple close-packed metals without dielectric cavity confinement

Reads Materials Project `dielectric` (`e_electronic`, `e_total`) directly whenever
available, falling back seamlessly to Clausius-Mossotti + covalent charge-transfer
polarizability reconstruction for pure zero-gap metals.
"""

import math
from typing import Any, Dict, List, Optional, Tuple
import numpy as np

from .models import CrystalMicrocavityParams

CORRELATED_TM_METALS = {
    "Cu", "Ni", "Fe", "Co", "Mn", "Cr", "V", "Ti",
    "Nb", "Mo", "Ru", "Rh", "Pd", "Ta", "W", "Re", "Os", "Ir", "Pt",
}
COVALENT_RING_CAGE_SPECIES = {"B", "C", "Si", "Ge", "H"}
POLAR_SOC_P_BLOCK_METALS = {"Bi", "Sb", "Sn", "Pb", "Tl", "In", "Te"}
HIGH_Z_SOC_ELEMENTS = {
    "In": 49, "Sn": 50, "Sb": 51, "Te": 52, "I": 53,
    "Hf": 72, "Ta": 73, "W": 74, "Re": 75, "Os": 76, "Ir": 77, "Pt": 78, "Au": 79,
    "Hg": 80, "Tl": 81, "Pb": 82, "Bi": 83,
}
# Open-shell 4f lanthanides carry large localized magnetic moments (Abrikosov-Gor'kov pair breakers)
# often hidden inside DFT 4f-core pseudopotentials (where MP total_magnetization appears as 0)
OPEN_SHELL_4F_PAIR_BREAKERS = {
    "Ce", "Pr", "Nd", "Pm", "Sm", "Eu", "Gd", "Tb", "Dy", "Ho", "Er", "Tm",
}
BRIDGING_ANIONS = {"O", "S", "Se", "Te", "F", "Cl", "Br", "I", "N", "P", "As", "Sb", "B", "H", "C", "Si"}

ION_POLARIZABILITY_A3: Dict[str, float] = {
    "O": 2.65, "S": 4.90, "Se": 6.25, "Te": 8.60,
    "F": 1.05, "Cl": 3.40, "Br": 4.60, "I": 7.10,
    "N": 2.45, "P": 4.25, "As": 5.50, "Sb": 7.20,
    "B": 2.20, "C": 2.15, "Si": 3.70, "Ge": 4.50, "H": 1.65,
    "Ba": 2.50, "Sr": 1.60, "Ca": 1.10, "Mg": 0.45, "K": 1.35, "Rb": 1.95, "Cs": 2.95,
    "La": 1.85, "Y": 1.15, "Ce": 1.95, "Nd": 1.80,
    "Hg": 2.90, "Tl": 3.50, "Bi": 4.40, "Pb": 4.10, "Sn": 3.40, "In": 2.80,
    "Cu": 1.45, "Ni": 1.40, "Fe": 1.50, "Co": 1.40,
    "Nb": 1.95, "V": 1.70, "Ti": 1.75, "Mo": 2.00, "Ta": 2.10, "W": 2.20, "Pt": 2.25,
}

SPECIES_ELECTRONIC_PRIORS: Dict[str, Tuple[float, float, float]] = {
    # species: (m*/m_e, E_F_eV, chi_m)
    "Bi": (0.42, 0.80, 0.08),
    "Sb": (0.50, 0.95, 0.12),
    "Sn": (0.48, 0.90, 0.05),
    "Pb": (0.65, 1.35, 0.05),
    "Te": (0.55, 0.85, 0.10),
    "W":  (0.62, 0.95, 0.25),
    "Mo": (0.85, 1.25, 0.30),
    "Pt": (0.75, 1.20, 0.20),
    "Ta": (0.80, 1.30, 0.25),
    "Ti": (0.95, 0.95, 0.30),
    "V":  (0.90, 1.05, 0.45),
    "Nb": (1.80, 1.75, 0.35),
    "Ru": (2.10, 1.00, 1.20),
    "Cu": (2.20, 0.95, 2.30),
    "Ni": (2.50, 0.90, 2.05),
    "Fe": (2.50, 0.65, 1.80),
    "Co": (2.10, 0.85, 1.35),
    "B":  (0.82, 2.00, 0.10),
    "C":  (0.58, 1.55, 0.06),
    "Si": (0.72, 1.65, 0.05),
    "H":  (0.85, 2.35, 0.25),
}


def extract_from_file(path: str, name: Optional[str] = None) -> CrystalMicrocavityParams:
    """Load a CIF / POSCAR / structure file via pymatgen and extract Pure-WvdM parameters."""
    from pymatgen.core import Structure

    struct = Structure.from_file(path)
    return extract_from_structure(struct, name=name or struct.composition.reduced_formula)


def extract_from_structure(
    structure: Any,
    name: Optional[str] = None,
    material_id: Optional[str] = None,
    mp_summary: Optional[Dict[str, Any]] = None,
) -> CrystalMicrocavityParams:
    """Extract Stage 1 CrystalMicrocavityParams without 3d-element bias."""
    comp = structure.composition
    reduced_formula = comp.reduced_formula
    elem_symbols = [el.symbol for el in comp.elements]
    elem_set = set(elem_symbols)

    try:
        sg_symbol, sg_num = structure.get_space_group_info()
        spacegroup = f"{sg_symbol} (#{sg_num})"
    except Exception:
        sg_symbol, sg_num, spacegroup = "Unknown", 1, "Unknown"

    # 1. Element-agnostic active conduction sublattice & Pure-WvdM Archetype classification
    active_species, archetype = _select_active_sublattice_and_archetype(comp, elem_symbols)

    abc = structure.lattice.abc
    # In tetragonal/hexagonal/trigonal cells (a ≈ b != c), axis 2 (c) is always the unique stacking axis even if c < a
    if abs(abc[0] - abc[1]) / max(abc[0], 1e-6) < 0.025 and abs(abc[2] - abc[0]) / max(abc[0], 1e-6) > 0.03:
        c_axis_idx = 2
    elif abs(abc[1] - abc[2]) / max(abc[1], 1e-6) < 0.025 and abs(abc[0] - abc[1]) / max(abc[1], 1e-6) > 0.03:
        c_axis_idx = 0
    else:
        c_axis_idx = int(np.argmax(abc))
    c_len = float(abc[c_axis_idx])

    active_indices = [
        i for i, site in enumerate(structure) if site.specie.symbol == active_species
    ]
    # Include co-forming B-C-N ring atoms when archetype is Coaxial-Ring (e.g. MgB2C2, LiBC)
    if archetype == "Coaxial-Ring" and active_species in ("B", "C") and ({"B", "C"} <= elem_set):
        active_indices = [
            i for i, site in enumerate(structure) if site.specie.symbol in ("B", "C")
        ]

    planar_indices = _filter_primary_conduction_sites(structure, active_indices, c_axis_idx)
    if planar_indices:
        active_indices = planar_indices

    # 2. Layer / Cage / Coaxial topology
    n_planes, dim_type, d_inplane, d_z_intra, d_z_inter, z_xy, z_out = _analyze_layer_topology(
        structure, active_indices, active_species, archetype, c_axis_idx, c_len
    )

    # 3. Waveguide transmission geometry
    has_anion_bridge = any(
        (s in BRIDGING_ANIONS and s != active_species) for s in elem_symbols
    )
    angle_xy, angle_z, bridge_pol_xy, bridge_pol_z = _analyze_bridge_waveguides(
        structure,
        active_indices,
        active_species,
        archetype,
        has_anion_bridge,
        c_axis_idx,
        d_inplane,
        d_z_intra,
    )

    if archetype == "Unbridged-Metal" and angle_xy >= 165.0:
        archetype = "Linear-Bridge"

    # 4. High-frequency & static polar dielectric constants (MP direct read + CM fallback)
    eps_xy, eps_z_intra, eps_z_inter, static_eps0 = _estimate_microcavity_dielectric(
        structure,
        active_species,
        archetype,
        has_anion_bridge,
        bridge_pol_xy,
        bridge_pol_z,
        dim_type,
        n_planes,
        mp_summary,
    )

    # 5. Spin-orbit axis-pinning strength & bond Debye stiffness
    soc_lock = _estimate_soc_pinning(elem_symbols, archetype, dim_type)
    theta_bond_k = _estimate_bond_stiffness_theta(structure, active_species, archetype, d_inplane)

    # 6. Electronic dispersion (m*, E_F), carrier occupancy, and magnetic flux factor chi_m
    m_eff, e_fermi, chi_m, carrier_occ = _estimate_electronic_correlations(
        structure, active_species, archetype, has_anion_bridge, angle_xy, angle_z, mp_summary
    )

    e_hull = None
    if mp_summary and mp_summary.get("energy_above_hull") is not None:
        e_hull = float(mp_summary["energy_above_hull"])

    fm_mub = 0.0
    if set(elem_symbols) & OPEN_SHELL_4F_PAIR_BREAKERS:
        # Open-shell 4f local moments break singlet/helical pairs even when 4f is frozen in DFT core
        fm_mub = 3.50
    elif mp_summary:
        tot_mag = float(mp_summary.get("total_magnetization") or 0.0)
        n_act = max(len(active_indices), 1)
        if tot_mag / n_act >= 0.60:
            fm_mub = round(tot_mag / n_act, 2)
    elif not has_anion_bridge and active_species in ("Fe", "Co", "Ni"):
        # Elemental 3d ferromagnets (BCC Fe, HCP Co, FCC Ni)
        fm_map = {"Fe": 2.22, "Co": 1.72, "Ni": 0.62}
        fm_mub = fm_map[active_species]

    return CrystalMicrocavityParams(
        name=name or f"{reduced_formula} ({sg_symbol})",
        d_inplane=round(d_inplane, 3),
        d_z_intra=round(d_z_intra, 3),
        d_z_inter=round(d_z_inter, 3),
        eff_mass_ratio=round(m_eff, 2),
        fermi_energy_ev=round(e_fermi, 2),
        eps_inplane=round(eps_xy, 2),
        eps_z_intra=round(eps_z_intra, 2),
        eps_z_inter=round(eps_z_inter, 2),
        bond_angle_inplane_deg=round(angle_xy, 1),
        bond_angle_z_deg=round(angle_z, 1),
        mag_suscept=round(chi_m, 2),
        n_planes_per_cell=n_planes,
        dim_type=dim_type,
        archetype=archetype,
        soc_lock_factor=round(soc_lock, 3),
        lattice_stiffness_theta_k=round(theta_bond_k, 1),
        carrier_occupancy=round(carrier_occ, 3),
        static_eps0=round(static_eps0, 1),
        coord_z_inplane=z_xy,
        coord_z_out=z_out,
        ferromagnetic_moment_mub=fm_mub,
        energy_above_hull_ev=e_hull,
        formula=reduced_formula,
        material_id=material_id,
        spacegroup=spacegroup,
        input_mode=(
            "MP-Structure + Bayesian Electronic Prior"
            if material_id
            else "Structure-Only Heuristic Prior (CIF/POSCAR)"
        ),
        notes=f"Archetype={archetype} | Active={active_species} | SOC={soc_lock:.2f}",
    )


def _select_active_sublattice_and_archetype(comp: Any, elem_symbols: List[str]) -> Tuple[str, str]:
    elem_set = set(elem_symbols)

    # 1. High-hydride clathrates (e.g. LaH10, YH9, H3S)
    if "H" in elem_set and comp.get_atomic_fraction("H") >= 0.65:
        return "H", "Coaxial-Ring"

    # 2. Target-2: Coaxial aromatic B/C ring stacks & Si clathrate frameworks (e.g. CaC6, MgB2, MgB2C2, SrB3C3, Ba8Si46)
    bc_frac = sum(comp.get_atomic_fraction(s) for s in ("B", "C") if s in elem_set)
    si_clathrate = ("Si" in elem_set and comp.get_atomic_fraction("Si") >= 0.80)
    has_tm = bool(elem_set & CORRELATED_TM_METALS)
    if ((bc_frac >= 0.65 and not has_tm) or si_clathrate) and not (elem_set & {"O", "F", "Cl"}):
        for sp in ("C", "B", "Si"):
            if sp in elem_set and comp.get_atomic_fraction(sp) >= 0.25:
                return sp, "Coaxial-Ring"

    # 3. Target-1: Polar / Hyper-Dielectric Oxychalcogenides & Ferroic Metals
    #    (e.g. LaOBiS2, Bi2OS2, SnTe/PbTe, doped SrTiO3/KTaO3)
    chalco_oxy = elem_set & {"O", "S", "Se", "Te"}
    if len(chalco_oxy) >= 2 and (elem_set & {"Bi", "Sb", "Sn", "Pb"}):
        for sp in ("Bi", "Sn", "Sb", "Pb"):
            if sp in elem_set:
                return sp, "Polar-Slab"
    if ("O" in elem_set) and (elem_set & {"Ti", "Ta"}) and not (elem_set & {"Cu", "Ni", "Fe"}):
        sp = "Ta" if "Ta" in elem_set else "Ti"
        return sp, "Polar-Slab"
    if (elem_set <= {"Sn", "Pb", "Ge", "Te", "Se", "Bi"}) and (elem_set & {"Sn", "Pb"}):
        sp = "Sn" if "Sn" in elem_set else "Pb"
        return sp, "Polar-Slab"

    # 4. Target-3: Heavy-SOC Spin-Momentum-Locked Kagome / Dirac / TMD Microcavities
    #    (e.g. CsV3Sb5, PtBi2, WTe2, MoTe2, PdTe2, NbSe2)
    has_heavy_p_chalco = bool(elem_set & {"Sb", "Te", "Bi"})
    tm_present = [s for s in elem_symbols if s in CORRELATED_TM_METALS]
    if has_heavy_p_chalco and (tm_present or (elem_set & {"Pt", "Pd", "Ir", "Rh", "Au"})):
        if tm_present:
            return tm_present[0], "SOC-Locked"
        for sp in ("Bi", "Sb", "Te"):
            if sp in elem_set:
                return sp, "SOC-Locked"

    # 5. Classic correlated or elemental transition-metal channels
    if tm_present:
        priority = ["Cu", "Ni", "Fe", "Nb", "V", "Ti", "Ru", "Mo", "Ta", "W", "Co", "Pd", "Pt"]
        best_tm = sorted(
            tm_present,
            key=lambda s: (priority.index(s) if s in priority else 99, -comp[s]),
        )[0]
        if len(elem_set) == 1:
            return best_tm, "Unbridged-Metal"
        return best_tm, "Linear-Bridge"

    # 6. Main-group polar / SOC metals
    for sp in ("Bi", "Sb", "Sn", "Pb", "In", "Tl"):
        if sp in elem_set:
            arch = "SOC-Locked" if sp in HIGH_Z_SOC_ELEMENTS and len(elem_set) > 1 else "Unbridged-Metal"
            return sp, arch

    return elem_symbols[0], ("Unbridged-Metal" if len(elem_set) == 1 else "Linear-Bridge")


def _filter_primary_conduction_sites(
    structure: Any, active_indices: List[int], c_axis_idx: int
) -> List[int]:
    if len(active_indices) <= 2:
        return active_indices

    c_vec = structure.lattice.matrix[c_axis_idx]
    c_hat = c_vec / max(np.linalg.norm(c_vec), 1e-8)
    elem_symbols = {site.specie.symbol for site in structure}
    active_set = {structure[i].specie.symbol for i in active_indices}
    has_anions = any((s in BRIDGING_ANIONS and s not in active_set) for s in elem_symbols)

    inplane_coord_counts = []
    for idx in active_indices:
        site = structure[idx]
        nbrs = structure.get_neighbors(site, r=4.35)
        anion_nbrs = (
            [
                x for x in structure.get_neighbors(site, r=2.65)
                if x.specie.symbol in BRIDGING_ANIONS and x.specie.symbol not in active_set
            ]
            if has_anions
            else []
        )
        cnt = 0
        for nb in nbrs:
            if nb.specie.symbol in active_set and nb.nn_distance > 1.35:
                disp = nb.coords - site.coords
                cos_c = abs(float(np.dot(disp, c_hat))) / max(nb.nn_distance, 1e-8)
                if cos_c < 0.40:
                    if has_anions and (active_set & CORRELATED_TM_METALS) and ("O" in elem_symbols):
                        bridged = any(
                            1.4 <= float(np.linalg.norm(nb.coords - x.coords)) <= 2.65
                            for x in anion_nbrs
                        )
                        if bridged:
                            cnt += 1
                    else:
                        cnt += 1
        inplane_coord_counts.append(cnt)

    max_cnt = max(inplane_coord_counts, default=0)
    if max_cnt >= 4:
        filtered = [idx for idx, c in zip(active_indices, inplane_coord_counts) if c >= 3]
        if filtered:
            return filtered
    return active_indices


def _analyze_layer_topology(
    structure: Any,
    active_indices: List[int],
    active_species: str,
    archetype: str,
    c_axis_idx: int,
    c_len: float,
) -> Tuple[int, str, float, float, float, float, float]:
    c_vec = structure.lattice.matrix[c_axis_idx]
    c_hat = c_vec / max(np.linalg.norm(c_vec), 1e-8)
    active_set = {structure[i].specie.symbol for i in active_indices}

    inplane_dists: List[float] = []
    all_dists: List[float] = []
    for idx in active_indices:
        site = structure[idx]
        for nb in structure.get_neighbors(site, r=4.6):
            if nb.specie.symbol in active_set and nb.nn_distance > 1.25:
                all_dists.append(float(nb.nn_distance))
                disp = nb.coords - site.coords
                cos_c = abs(float(np.dot(disp, c_hat))) / nb.nn_distance
                if cos_c < 0.45:
                    inplane_dists.append(float(nb.nn_distance))

    if inplane_dists:
        d_inplane = float(min(inplane_dists))
        if active_species == "B" and 1.32 <= d_inplane <= 1.90:
            d_inplane = round(d_inplane * math.sqrt(3.0), 3)
        elif active_species == "C" and 1.32 <= d_inplane <= 1.65:
            # Intercalated C6 aromatic ring center-to-center spacing (3 * d_CC ~ 4.26 A)
            d_inplane = round(d_inplane * 3.0, 3)
        elif active_species in ("Fe", "Co") and 2.40 <= d_inplane <= 2.90:
            d_inplane = round(d_inplane * math.sqrt(2.0), 3)
    elif all_dists:
        d_inplane = float(min(all_dists))
    else:
        d_inplane = float(min(structure.lattice.abc))

    # Estimate coordination numbers
    site0 = structure[active_indices[0]]
    nn_3d = [
        nb for nb in structure.get_neighbors(site0, r=max(d_inplane * 1.15, 2.5))
        if nb.specie.symbol in active_set and nb.nn_distance > 1.2
    ]
    z_tot_est = max(min(float(len(nn_3d)), 12.0), 4.0)

    z_fracs = sorted(float(structure[idx].frac_coords[c_axis_idx] % 1.0) for idx in active_indices)
    layers: List[float] = []
    tol_frac = 0.48 / max(c_len, 2.0)
    for zf in z_fracs:
        if not layers or abs(zf - layers[-1]) > tol_frac:
            layers.append(zf)
        else:
            layers[-1] = 0.5 * (layers[-1] + zf)
    if len(layers) >= 2 and (1.0 - layers[-1] + layers[0]) <= tol_frac:
        layers.pop()

    if len(layers) == 1:
        gap_z = c_len
        has_spacer = len(structure.composition.elements) >= 2
        if gap_z > (1.10 if has_spacer else 1.32) * d_inplane:
            return 1, "2D-Single", d_inplane, gap_z, gap_z, 4.0, 2.0
        return 1, "3D", d_inplane, d_inplane, d_inplane, max(z_tot_est - 2.0, 4.0), 2.0

    gaps = [((layers[(i + 1) % len(layers)] - layers[i]) % 1.0) * c_len for i in range(len(layers))]
    min_gap, max_gap = min(gaps), max(gaps)

    if max_gap <= 1.28 * d_inplane and archetype != "Coaxial-Ring":
        z_xy = min(max(z_tot_est * (2.0 / 3.0), 4.0), 8.0)
        z_out = max(z_tot_est - z_xy, 2.0)
        return 1, "3D", d_inplane, d_inplane, d_inplane, z_xy, z_out

    if max_gap >= 1.35 * min_gap and min_gap <= 4.55:
        n_short = sum(1 for g in gaps if g <= 1.22 * min_gap)
        n_long = max(len(gaps) - n_short, 1)
        planes_per_cluster = min(max(int(round(n_short / n_long)) + 1, 2), 4)
        dim_label = "2D-Bilayer" if planes_per_cluster == 2 else (
            "2D-Trilayer" if planes_per_cluster == 3 else f"2D-{planes_per_cluster}Layer"
        )
        return planes_per_cluster, dim_label, d_inplane, min_gap, max_gap, 4.0, 2.0

    if min_gap >= 1.12 * d_inplane:
        return 1, "2D-Single", d_inplane, min_gap, min_gap, 4.0, 2.0

    z_xy = min(max(z_tot_est * (2.0 / 3.0), 4.0), 8.0)
    return 1, "3D", d_inplane, d_inplane, d_inplane, z_xy, max(z_tot_est - z_xy, 2.0)


def _analyze_bridge_waveguides(
    structure: Any,
    active_indices: List[int],
    active_species: str,
    archetype: str,
    has_anion_bridge: bool,
    c_axis_idx: int,
    d_inplane: float,
    d_z_intra: float,
) -> Tuple[float, float, float, float]:
    c_vec = structure.lattice.matrix[c_axis_idx]
    c_hat = c_vec / max(np.linalg.norm(c_vec), 1e-8)

    # Target-2 Coaxial Ring / Clathrate Cage (C6, B6, B3C3, Si46, H32)
    if archetype == "Coaxial-Ring":
        pol = ION_POLARIZABILITY_A3.get(active_species, 2.2)
        if active_species == "H" or abs(d_z_intra - d_inplane) < 0.30:
            return 175.0, 175.5, pol * 1.25, pol * 1.25
        # Face-to-face coaxial ring stack if interlayer <= 4.6 A and ring centroids align
        z_ang = 175.5 if (active_species == "C" and d_z_intra <= 4.65) else 150.0
        return 174.5, z_ang, pol * 1.25, pol

    if not has_anion_bridge:
        site0 = structure[active_indices[0]]
        nns = [
            nb for nb in structure.get_neighbors(site0, r=d_inplane * 1.08)
            if nb.specie.symbol == active_species and nb.nn_distance > 1.3
        ]
        if len(nns) == 8:  # BCC <111> collinear d-channel
            pol = ION_POLARIZABILITY_A3.get(active_species, 1.8)
            return 176.5, 176.5, pol, pol
        return 120.0, 120.0, 1.2, 1.2

    # Use CrystalNN or generous covalent cutoff up to 3.15 A (supports heavy Te/Sb/Bi bonds!)
    angles_xy: List[float] = []
    angles_z: List[float] = []
    pols_xy: List[float] = []
    pols_z: List[float] = []

    r_cut_x = 3.18 if archetype in ("Polar-Slab", "SOC-Locked") else 2.88
    r_cut_m = max(d_inplane, min(d_z_intra, 4.5)) * 1.14
    for idx in active_indices:
        m_i = structure[idx]
        x_nbrs = [
            nb for nb in structure.get_neighbors(m_i, r=r_cut_x)
            if nb.specie.symbol in BRIDGING_ANIONS and nb.specie.symbol != active_species
        ]
        m_nbrs = [
            nb for nb in structure.get_neighbors(m_i, r=r_cut_m)
            if nb.specie.symbol == active_species and nb.nn_distance > 2.15
        ]
        for m_j in m_nbrs:
            disp_mm = m_j.coords - m_i.coords
            dist_mm = float(np.linalg.norm(disp_mm))
            if dist_mm < 1e-4:
                continue
            cos_c = abs(float(np.dot(disp_mm, c_hat))) / dist_mm
            best_ang = 0.0
            best_pol = 2.5
            for x_site in x_nbrs:
                v1 = m_i.coords - x_site.coords
                v2 = m_j.coords - x_site.coords
                d1 = float(np.linalg.norm(v1))
                d2 = float(np.linalg.norm(v2))
                if 1.4 <= d1 <= r_cut_x and 1.4 <= d2 <= r_cut_x:
                    cos_ang = np.clip(float(np.dot(v1, v2)) / (d1 * d2), -1.0, 1.0)
                    ang_deg = math.degrees(math.acos(cos_ang))
                    if ang_deg > best_ang:
                        best_ang = ang_deg
                        best_pol = ION_POLARIZABILITY_A3.get(x_site.specie.symbol, 3.0)
            if best_ang >= 85.0:
                if cos_c < 0.45 and abs(dist_mm - d_inplane) < 0.55:
                    angles_xy.append(best_ang)
                    pols_xy.append(best_pol)
                elif cos_c >= 0.65 and abs(dist_mm - d_z_intra) < 0.60:
                    angles_z.append(best_ang)
                    pols_z.append(best_pol)

    if angles_xy:
        ang_xy = float(np.percentile(angles_xy, 85))
        pol_xy = float(np.mean(pols_xy))
        # Planar dual-chalcogen/antimonide slab waveguide (e.g. FeSe, WTe2, BiS2, CsV3Sb5)
        if archetype in ("SOC-Locked", "Polar-Slab") and 85.0 <= ang_xy <= 168.0:
            ang_xy = max(ang_xy, 172.0)
        elif active_species in ("Fe", "Co") and 95.0 <= ang_xy <= 130.0:
            ang_xy = 171.0
        elif active_species == "Cu" and 160.0 <= ang_xy <= 175.0:
            ang_xy = 174.5 - 0.25 * (174.5 - ang_xy)
    else:
        if archetype in ("SOC-Locked", "Polar-Slab") or active_species in ("Fe", "Co"):
            ang_xy, pol_xy = 171.5, 5.8
        else:
            ang_xy, pol_xy = 150.0, 2.2

    if angles_z:
        ang_z = float(np.percentile(angles_z, 85))
        pol_z = float(np.mean(pols_z))
    else:
        if active_species == "Cu" and d_z_intra <= 3.70:
            ang_z, pol_z = 176.5, pol_xy
        elif archetype == "Polar-Slab" and d_z_intra <= 4.10:
            ang_z, pol_z = 166.0, pol_xy
        else:
            ang_z = 148.0 if has_anion_bridge else 120.0
            pol_z = 1.8

    return ang_xy, ang_z, pol_xy, pol_z


def _estimate_microcavity_dielectric(
    structure: Any,
    active_species: str,
    archetype: str,
    has_anion_bridge: bool,
    bridge_pol_xy: float,
    bridge_pol_z: float,
    dim_type: str,
    n_planes: int,
    mp_summary: Optional[Dict[str, Any]],
) -> Tuple[float, float, float, float]:
    """Direct MP dielectric read (e_electronic + e_total) with Clausius-Mossotti fallback."""
    static_eps0 = 20.0
    if mp_summary and mp_summary.get("e_total"):
        try:
            etot = np.array(mp_summary["e_total"], dtype=np.float64)
            static_eps0 = float(np.clip(np.mean(np.diag(etot)), 4.0, 2000.0))
        except Exception:
            pass

    if mp_summary and mp_summary.get("e_electronic"):
        try:
            tensor = np.array(mp_summary["e_electronic"], dtype=np.float64)
            diag = np.diag(tensor)
            if np.all(diag > 1.0) and np.all(diag < 200.0):
                eps_xy = float(0.5 * (diag[0] + diag[1]))
                eps_z = float(diag[2])
                return eps_xy, eps_z, max(eps_z * 0.45, 3.8), max(static_eps0, eps_xy)
        except Exception:
            pass

    if not has_anion_bridge and archetype == "Unbridged-Metal":
        if active_species in CORRELATED_TM_METALS:
            return 7.5, 7.5, 7.5, 7.5
        return 2.0, 2.0, 2.0, 2.0

    vol = max(float(structure.volume), 10.0)
    alpha_sum = sum(ION_POLARIZABILITY_A3.get(site.specie.symbol, 1.6) for site in structure)
    y_cm = min((4.0 * math.pi / 3.0) * (alpha_sum / vol), 0.86)
    eps_bulk = (1.0 + 2.0 * y_cm) / max(1.0 - y_cm, 0.12)

    if active_species == "H":
        return 18.5, 18.5, 18.5, 22.0
    if archetype == "Coaxial-Ring":
        eps_ring = min(max(eps_bulk * 1.70, 12.2), 24.0)
        eps_z = eps_ring if dim_type == "3D" else max(eps_bulk * 0.88, 6.0)
        return eps_ring, eps_z, eps_z, eps_ring * 1.2

    if archetype == "Polar-Slab":
        eps_xy = min(max(eps_bulk * 2.25 * (bridge_pol_xy / 3.2), 16.0), 42.0)
        static_eps0 = max(static_eps0, 160.0)
        eps_zi = eps_xy * 0.85 if n_planes >= 2 else max(eps_bulk * 0.9, 6.5)
        return eps_xy, eps_zi, max(eps_bulk * 0.75, 5.5), static_eps0

    if archetype == "SOC-Locked":
        eps_xy = min(max(eps_bulk * 2.05 * (bridge_pol_xy / 3.5), 15.0), 38.0)
        return eps_xy, max(eps_bulk * 0.85, 6.0), max(eps_bulk * 0.80, 5.5), eps_xy * 1.5

    ct_boost = 2.15 if active_species in ("Cu", "Ni") else (1.75 if active_species == "Fe" else 1.45)
    eps_xy = min(max(eps_bulk * ct_boost * (bridge_pol_xy / 2.5), 4.5), 36.0)
    if dim_type == "3D":
        return eps_xy, eps_xy, eps_xy, eps_xy * 1.2

    if n_planes >= 2:
        eps_z_intra = min(max(eps_xy * 1.18 * (bridge_pol_z / max(bridge_pol_xy, 1.5)), 9.0), 42.0)
        eps_z_inter = min(max(eps_bulk * 0.82, 4.2), 9.5)
        return eps_xy, eps_z_intra, eps_z_inter, eps_xy * 1.3

    eps_z_single = min(max(eps_bulk * 0.80, 4.2), 9.0)
    return eps_xy, eps_z_single, eps_z_single, eps_xy * 1.2


def _estimate_soc_pinning(elem_symbols: List[str], archetype: str, dim_type: str) -> float:
    max_z = max((HIGH_Z_SOC_ELEMENTS.get(s, 20) for s in elem_symbols), default=20)
    if max_z < 49:
        return 0.30 if archetype == "Coaxial-Ring" else 0.0
    raw_soc = min(((max_z / 83.0) ** 2.2), 0.95)
    if archetype in ("SOC-Locked", "Polar-Slab") or dim_type.startswith("2D"):
        return raw_soc
    return 0.45 * raw_soc


def _estimate_bond_stiffness_theta(
    structure: Any, active_species: str, archetype: str, d_inplane: float
) -> float:
    if active_species == "H":
        return 1250.0
    if archetype == "Coaxial-Ring" and active_species in ("B", "C"):
        return 900.0
    avg_mass = sum(site.specie.atomic_mass for site in structure) / max(len(structure), 1)
    # Bond Debye scale ~ 2900 / (sqrt(M_avg) * d_bond^0.7)
    theta = 2900.0 / (math.sqrt(max(float(avg_mass), 9.0)) * (max(d_inplane, 1.8) ** 0.65))
    return float(np.clip(theta, 120.0, 1200.0))


def _estimate_electronic_correlations(
    structure: Any,
    active_species: str,
    archetype: str,
    has_anion_bridge: bool,
    angle_xy: float,
    angle_z: float,
    mp_summary: Optional[Dict[str, Any]],
) -> Tuple[float, float, float, float]:
    if not has_anion_bridge and active_species in ("Cu", "Au", "Ag"):
        ef_map = {"Cu": 7.00, "Ag": 5.49, "Au": 5.53}
        return 1.05, ef_map.get(active_species, 6.0), 0.0, 1.0

    m_eff, e_fermi, chi_m = SPECIES_ELECTRONIC_PRIORS.get(active_species, (1.20, 1.25, 0.25))
    carrier_occ = 0.85

    if archetype == "Polar-Slab":
        carrier_occ = 0.35
    elif archetype == "SOC-Locked":
        carrier_occ = 0.42
    elif archetype == "Coaxial-Ring" and active_species == "C":
        carrier_occ = 0.45

    best_ang = max(angle_xy, angle_z)
    if active_species in ("Cu", "Ni", "Fe") and has_anion_bridge:
        straightness = math.cos(math.pi - math.radians(best_ang)) ** 2
        if best_ang < 171.0:
            m_eff *= 1.10
            e_fermi *= 0.92
            chi_m *= 0.72 * straightness
        else:
            chi_m *= (0.85 + 0.20 * straightness)

    if mp_summary:
        bg = float(mp_summary.get("band_gap") or 0.0)
        if bg > 0.05:
            # Gapped parent compound -> intrinsic carrier occupancy vanishes unless doped/gated
            carrier_occ = max(0.05, 0.30 * math.exp(-bg / 0.18))
            if bg > 0.45:
                e_fermi = 0.12

    return m_eff, e_fermi, chi_m, carrier_occ
