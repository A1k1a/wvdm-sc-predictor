"""Stage 4: English Diagnostic Report Generator & Experimental Guidance."""

import math
from typing import List
from .models import CouplingBreakdown, CrystalMicrocavityParams, DiagnosticReport, SimulationResult

EPITAXIAL_SUBSTRATES = [
    ("LaAlO3 (LAO)", 3.789),
    ("NdGaO3 (NGO)", 3.863),
    ("LSAT", 3.868),
    ("SrTiO3 (STO)", 3.905),
    ("DyScO3 (DSO)", 3.944),
    ("KTaO3 (KTO)", 3.989),
    ("MgO", 4.212),
]


def generate_experimental_recommendations(
    mat: CrystalMicrocavityParams,
    coupling: CouplingBreakdown,
    sim: SimulationResult,
) -> List[str]:
    recs: List[str] = []
    min_angle = min(mat.bond_angle_inplane_deg, mat.bond_angle_z_deg)

    if mat.archetype == "Linear-Bridge" and min_angle < 174.0 and mat.d_inplane >= 3.4:
        target_a = round(mat.d_inplane * 0.985, 3)
        best_sub, best_a = min(EPITAXIAL_SUBSTRATES, key=lambda item: abs(item[1] - target_a))
        strain_pct = ((best_a - mat.d_inplane) / mat.d_inplane) * 100.0
        recs.append(
            f"Chemical Internal Pressure / Epitaxial Strain: Bridge angle ({min_angle:.1f} deg) "
            f"suffers radiative scattering loss. Substitute larger A-site cations (Goldschmidt t -> 1.00) "
            f"or grow thin films on {best_sub} (a_sub = {best_a:.3f} A, mismatch {strain_pct:+.2f}%) to pin ~180 deg."
        )

    if mat.carrier_occupancy < 0.55 and coupling.pseudogap_t_star_k > 15.0:
        recs.append(
            f"Quantum-Well Confinement & Electrostatic Gating (carrier occupancy n_occ = {mat.carrier_occupancy:.2f}): "
            f"Extended de Broglie envelope (xi_env = {coupling.xi_env_a:.2f} A) yields strong pair potential "
            f"(T* = {coupling.pseudogap_t_star_k:.1f} K), but macroscopic superfluid stiffness is carrier-density limited. "
            f"Confine within 2-4 unit-cell quantum wells and apply ionic-liquid gating or aliovalent doping (n_occ -> 0.75)."
        )

    if coupling.cdw_stability_factor < 0.96:
        recs.append(
            f"Competing-Phase Suppression ({coupling.cdw_risk_level}, stability factor {coupling.cdw_stability_factor:.2f}): "
            f"Mitigate competing CDW / soft-phonon distortion via mild isoelectronic chemical pressure (1-3 GPa equivalent) "
            f"or rigid covalent sublattice alloying."
        )

    if mat.dim_type.startswith("2D") and coupling.k_z_inter_mev < 0.5:
        target_mev = max(sim.zero_temp_gap_2delta_mev, coupling.j_ev_xy_mev, 10.0)
        target_thz = target_mev * 0.2418
        recs.append(
            f"THz Epsilon-Near-Zero (ENZ) Metamaterial Cladding: Weak c-axis Josephson coupling "
            f"(K_z,inter = {coupling.k_z_inter_mev:.3f} meV). Interface with doped InSb / Bi2Se3 / SrTiO3 "
            f"ENZ cladding tuned near {target_thz:.1f} THz ({target_mev:.1f} meV) to reinforce interlayer phase locking."
        )

    if not recs:
        recs.append(
            "Balanced Microcavity Regime: Structure satisfies envelope reach, low radiative waveguide loss, "
            "and Coulomb screening; prioritize low-disorder stoichiometric synthesis and Meissner diamagnetic verification."
        )

    return recs


def build_diagnostic_report(
    mat: CrystalMicrocavityParams,
    coupling: CouplingBreakdown,
    sim: SimulationResult,
) -> DiagnosticReport:
    return DiagnosticReport(
        material=mat,
        coupling=coupling,
        simulation=sim,
        experimental_recommendations=generate_experimental_recommendations(mat, coupling, sim),
    )


def unresolved_crossing(coupling: CouplingBreakdown, simulation: SimulationResult) -> bool:
    """Separate grid-limited legacy endpoints from explicit pre-screen exclusions."""
    return coupling.passes_prescreen and not (
        simulation.temps_k[0] < simulation.predicted_tc_k < simulation.temps_k[-1]
    )


def format_markdown_report(report: DiagnosticReport) -> str:
    """Format DiagnosticReport in clean English GitHub-Flavored Markdown."""
    m = report.material
    c = report.coupling
    s = report.simulation
    lam_ab = f"{s.lambda_ab0_nm:.1f} nm" if math.isfinite(s.lambda_ab0_nm) else "no finite model estimate"
    lam_c = f"{s.lambda_c0_nm:.1f} nm" if math.isfinite(s.lambda_c0_nm) else "no finite model estimate"
    gam_str = f"{s.anisotropy_gamma:.1f}" if math.isfinite(s.anisotropy_gamma) else "inf"
    exp_str = f"{m.exp_tc_k:.1f} K" if m.exp_tc_k is not None else "Unmeasured / Candidate"

    if unresolved_crossing(c, s):
        return (
            f"## Historical empirical model — {m.name}\n\n"
            f"**Transition unresolved** on {s.temps_k[0]:g}–{s.temps_k[-1]:g} K. "
            "Extend and refine the temperature grid and repeat independent seeds. "
            "Phase classification, gap and penetration-depth estimates are withheld.\n\n"
            f"Input provenance: {m.input_mode}. Experimental reference: {exp_str}."
        )

    lines = [
        f"## WvdM Superconductivity Diagnostic Report — `{m.name}`",
        "",
        "Historical empirical prediction. All inferred observables depend on model assumptions.",
        "### 1. Structural & Pure-WvdM 4-Rule Microcavity Audit",
        f"- **Formula / Spacegroup / Archetype**: `{m.formula or m.name}` | `{m.spacegroup or 'N/A'}` | **`{m.archetype}`** (`{m.material_id or 'Custom'}`)",
        f"- **Parameter Provenance Mode**: `{m.input_mode}`",
        f"- **Channel Dimensionality & Spacings**: `{m.dim_type}` (`n_planes = {m.n_planes_per_cell}`, "
        f"$d_{{xy}} = {m.d_inplane:.2f}\\text{{ \\AA}}$, $d_{{z,\\text{{intra}}}} = {m.d_z_intra:.2f}\\text{{ \\AA}}$, "
        f"$d_{{z,\\text{{inter}}}} = {m.d_z_inter:.2f}\\text{{ \\AA}}$)",
        f"- **Rule 1 [Envelope Reach $\\xi_{{\\text{{env}}}}/d \\ge 0.85$]**: $\\xi_{{\\text{{env}}}} = {c.xi_env_a:.2f}\\text{{ \\AA}}$, "
        f"$\\xi_{{\\text{{env}}}}/d = {c.envelope_reach_ratio:.2f}$ | "
        f"**Rule 2 [High-$Q$ Cavity]**: $\\epsilon_\\infty = {max(m.eps_inplane, m.eps_z_intra):.1f}$, "
        f"$\\Theta_{{\\text{{bond}}}} = {m.lattice_stiffness_theta_k:.0f}\\text{{ K}}$ ($\\mathcal{{F}}_{{\\text{{DW}}}} = {c.thermal_cavity_stability:.3f}$)",
        f"- **Rule 3 [Toroidal Axis Pinning]**: Boost `{c.axis_pinning_boost:.3f}` (`SOC = {m.soc_lock_factor:.2f}`) | "
        f"**Rule 4 [Coulomb Stealth $V_C/J_{{\\text{{ev}}}} < 0.35$]**: `{c.coulomb_stealth_ratio:.3f}` ($\\epsilon_0 = {m.static_eps0:.0f}$)",
        f"- **Native WvdM Rules Passed**: **`{c.pure_wvdm_rules_passed} / 4`** | **Coordination-Weighted WMRI**: **`{c.wmri_score:.3f}`** | "
        f"**Competing-Phase Risk**: `{c.cdw_risk_level}`",
        "",
        "### 2. Effective Pairing Kernel Energy Breakdown",
        f"- **Evanescent Cavity Attraction $J_{{\\text{{ev}}}}$**: In-plane `{c.j_ev_xy_mev:.3f} meV` | "
        f"Intra-multilayer `{c.j_ev_z_intra_mev:.3f} meV` | Inter-cell spacer `{c.j_ev_z_inter_mev:.4f} meV`",
        f"- **Toroidal Magnetic Flux Closure $|V_{{\\text{{Toroidal-Mag}}}}|$**: In-plane `{c.v_toroidal_mag_xy_mev:.5f} meV` | "
        f"Out-of-plane `{c.v_toroidal_mag_z_mev:.5f} meV`",
        f"- **Screened & Retarded Coulomb Residual $V_{{\\text{{Coulomb}}}}^{{\\text{{renorm}}}}$**: In-plane `{c.v_coulomb_xy_mev:.3f} meV` | "
        f"Intra-multilayer `{c.v_coulomb_z_intra_mev:.3f} meV`",
        f"- **Superfluid Stiffness Weight $f_s \\cdot n_{{\\text{{occ}}}}$**: `{c.superfluid_fraction_fs:.3f}` | "
        f"**Net Phase Stiffness**: $K_{{xy}} = {c.k_xy_mev:.3f}\\text{{ meV}}$, "
        f"$K_{{z,\\text{{intra}}}} = {c.k_z_intra_mev:.3f}\\text{{ meV}}$, "
        f"$K_{{z,\\text{{inter}}}} = {c.k_z_inter_mev:.4f}\\text{{ meV}}$",
        f"- **Inferred Pairing Symmetry**: **{c.pairing_symmetry}**",
        "",
        "### 3. Phase-Transition & Dual-Axis Meissner Observables",
        f"- **Model phase estimate**: **{s.phase_state}** (Device: `{s.device_used}`, Runtime `{s.elapsed_sec:.2f} s`)",
        f"- **Local Pair-Formation Scale $T^*$**: `{c.pseudogap_t_star_k:.1f} K` | "
        f"**Predicted Critical Temperature $T_c$**: **`{s.predicted_tc_k:.1f} K`** "
        f"(Approx. block jackknife range: `[{s.tc_ci_low_k:.1f}, {s.tc_ci_high_k:.1f}] K` | Exp: `{exp_str}`)",
        f"- **Zero-Temperature Pairing Gap $2\\Delta(0)$**: `{s.zero_temp_gap_2delta_mev:.2f} meV` ($2\\Delta(0) / k_B T_c = {s.gap_to_tc_ratio:.2f}$)",
        f"- **Zero-Temperature London Penetration Depths**: $\\lambda_{{ab}}(0) = \\text{{{lam_ab}}}$ | "
        f"$\\lambda_c(0) = \\text{{{lam_c}}}$ (Anisotropy $\\gamma_\\lambda = {gam_str}$)",
        "",
        "### 4. Experimental Tuning & Stabilization Actionables",
    ]
    for rec in report.experimental_recommendations:
        lines.append(f"- {rec}")
    if m.citations:
        lines.append("")
        lines.append("### 5. Parameter Literature References")
        for cit in m.citations:
            lines.append(f"- {cit}")
    return "\n".join(lines)
