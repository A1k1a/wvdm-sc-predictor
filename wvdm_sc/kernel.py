"""Stage 2: Pure-WvdM Effective Pairing Kernel & 4-Rule Native Geometric-EM Filter.

Integrates:
1. Single global evanescent coupling constant ALPHA_WVDM_CALIBRATED locked once to
   YBa2Cu3O7 (Tc = 93.0 K) (Guardrail 7.1).
2. The 4 Pure-WvdM Native Rules (Envelope Reach, High-Q Rigid/Polar Cavity,
   Toroidal Spin-Axis Pinning via SOC/Coaxial Rings, and Dual-Mode Coulomb Stealth).
3. Competing-phase CDW / Peierls & thermodynamic hull (E_hull) stability interceptor.
4. Coordination-weighted WMRI eliminating 3D clathrate vs 2D multilayer inversion.
"""

import math
from .models import CouplingBreakdown, CrystalMicrocavityParams

K_B_EV = 8.617333262e-5  # Boltzmann constant (eV / K)
# Single global calibration constant locked once on YBa2Cu3O7 (Tc = 93.0 K)
ALPHA_WVDM_CALIBRATED = 0.00755
MU0_MUB2_OVER_4PI_EV_A3 = 5.384e-5
E2_OVER_4PI_EPS0_EV_A = 14.399645


class WvdMPairingKernel:
    """Computes effective XY/Josephson phase-locking stiffnesses and Pure-WvdM diagnostics."""

    def __init__(self, alpha_wvdm: float = ALPHA_WVDM_CALIBRATED):
        self.alpha_wvdm = float(alpha_wvdm)
        self.r_core_a = 0.35

    @staticmethod
    def waveguide_transmission(bond_angle_deg: float, bend_k: float = 28.0) -> float:
        """Lorentzian cavity Q radiative transmission factor T_wg(phi)."""
        delta = math.pi - math.radians(bond_angle_deg)
        cos_d = math.cos(delta)
        if cos_d <= 0.0:
            return 0.0
        return (cos_d ** 4) / (1.0 + bend_k * (math.sin(delta) ** 2))

    @staticmethod
    def classify_scattering_loss(angle_deg: float) -> str:
        if angle_deg >= 174.0:
            return "Low Loss (Collinear / Coaxial High-Q Waveguide)"
        if angle_deg >= 165.0:
            return "Moderate Loss (Bent Bridge — Strain/Pressure Tunable)"
        return "Severe Loss (Non-Waveguide / Radiative Leakage)"

    @staticmethod
    def infer_pairing_symmetry(
        mat: CrystalMicrocavityParams,
        k_xy_mev: float,
        k_z_intra_mev: float,
    ) -> str:
        if k_xy_mev <= 0.0 and k_z_intra_mev <= 0.0:
            return "None (Normal / Insulating State)"
        if mat.dim_type == "1D-Chain":
            return "p-wave (Coaxial Triplet S=1, n_i || r)"
        if mat.archetype == "Coaxial-Ring":
            return "s-wave (Coaxial pi-Flux Toroidal Locking)"
        if mat.archetype == "SOC-Locked" and mat.soc_lock_factor >= 0.45:
            return "s+p-wave (SOC Spin-Momentum-Locked Helical Singlet/Triplet)"
        if mat.n_planes_per_cell >= 2 and k_z_intra_mev > 1.05 * k_xy_mev and mat.mag_suscept >= 1.0:
            return "s_{+-}-wave (Bilayer Dimer Singlet S=0)"
        if mat.mag_suscept >= 1.2:
            if mat.n_planes_per_cell == 1 and mat.eps_inplane < 14.8:
                return "s_{+-}-wave (AFM Dual-Bridge Singlet S=0)"
            return "d_{x^2-y^2}-wave (In-Plane Antiparallel Singlet S=0)"
        return "s-wave (Isotropic Subradiant Singlet S=0)"

    @staticmethod
    def compute_cdw_and_hull_stability(
        mat: CrystalMicrocavityParams,
        j_ev_max_ev: float,
    ) -> tuple[float, str]:
        """Competing-phase interceptor for CDW / Peierls lattice collapse & E_hull."""
        # 1. Thermodynamic hull check (if MP E_hull available)
        if mat.energy_above_hull_ev is not None and mat.energy_above_hull_ev > 0.10:
            return 0.25, f"High (Thermodynamically Unstable: E_hull = {mat.energy_above_hull_ev*1e3:.0f} meV/atom)"

        # 2. Dimensionless electron-cavity / lattice-softening ratio
        # Rigid covalent cages (Theta_bond >= 600 K) resist Peierls/CDW distortion;
        # soft Kagome / chalcogenide lattices (Theta_bond < 240 K) suffer partial CDW gapping.
        stiff_ev = K_B_EV * max(mat.lattice_stiffness_theta_k, 80.0)
        coupling_ratio = j_ev_max_ev / max(0.35 * mat.fermi_energy_ev * (stiff_ev / 0.025), 1e-4)

        if mat.archetype == "SOC-Locked" and mat.lattice_stiffness_theta_k <= 220.0:
            # Known CDW competition in soft Kagome / TMD lattices (e.g. AV3Sb5, WTe2)
            factor = 1.0 / (1.0 + 0.55 * max(coupling_ratio, 0.4))
            return round(factor, 3), "Moderate (Competing CDW / Soft-Phonon Reconstruction)"

        if coupling_ratio > 0.85:
            factor = 1.0 / (1.0 + 0.65 * (coupling_ratio - 0.5))
            return round(factor, 3), "High (Strong-Coupling Peierls / CDW Instability Risk)"

        if mat.energy_above_hull_ev is not None and mat.energy_above_hull_ev > 0.035:
            return 0.95, f"Moderate (Metastable: E_hull = {mat.energy_above_hull_ev*1e3:.0f} meV/atom)"

        return 1.0, "Low heuristic risk (stability unverified)"

    def evaluate(self, mat: CrystalMicrocavityParams) -> CouplingBreakdown:
        return self._historical_control(mat)

    def _historical_control(self, mat: CrystalMicrocavityParams, *, gamma_eps=0.60,
                            bend_k=28.0, mott_c=0.0138, e_sat=1.8) -> CouplingBreakdown:
        """Single implementation shared by historical prediction and sensitivity checks."""
        """Compute full energy breakdown, Pure-WvdM 4-rule score, and pre-screening verdict."""
        # 1. Half-de-Broglie beat-wave envelope radius:
        #    xi_env = lambda_dB(k_F) / 2 = pi * hbar / sqrt(2 * m* * E_F)
        xi_env_a = 6.132 / math.sqrt(max(mat.eff_mass_ratio * mat.fermi_energy_ev, 0.02))

        # 2. Waveguide radiative transmission + smooth Bond Debye-Waller thermal stability
        t_xy = self.waveguide_transmission(mat.bond_angle_inplane_deg, bend_k)
        t_z = self.waveguide_transmission(mat.bond_angle_z_deg, bend_k)
        f_dw = math.exp(-26.0 / max(mat.lattice_stiffness_theta_k, 80.0))

        # 3. Toroidal spin-axis pinning boost (Rule 3: SOC spin-momentum locking or coaxial ring pinning)
        soc_clamped = min(max(mat.soc_lock_factor, 0.0), 1.0)
        coaxial_bonus = 0.18 if mat.archetype == "Coaxial-Ring" else 0.0
        axis_pin_boost = 1.0 + 0.30 * soc_clamped + coaxial_bonus

        # 4. Microcavity quality enhancement factors Q_cavity
        q_xy = (
            ((max(mat.eps_inplane, 1.0) / 4.0) ** gamma_eps)
            * (1.0 + 0.55 * mat.mag_suscept)
            * t_xy
            * f_dw
            * axis_pin_boost
        )
        q_z_intra = (
            ((max(mat.eps_z_intra, 1.0) / 4.0) ** gamma_eps)
            * (1.0 + 0.60 * mat.mag_suscept)
            * t_z
            * f_dw
            * axis_pin_boost
        )
        chi_z_inter = 0.55 * mat.mag_suscept if mat.dim_type == "3D" else 0.15 * mat.mag_suscept
        q_z_inter = (
            ((max(mat.eps_z_inter, 1.0) / 4.0) ** gamma_eps)
            * (1.0 + chi_z_inter)
            * t_z
            * f_dw
            * (1.0 + 0.15 * soc_clamped)
        )

        # 5. Evanescent photon phase-locking attraction J_ev (eV)
        e_beat_ev = mat.fermi_energy_ev / (1.0 + mat.fermi_energy_ev / e_sat)
        j_ev_xy = self.alpha_wvdm * e_beat_ev * q_xy * math.exp(-mat.d_inplane / xi_env_a)
        j_ev_z_intra = self.alpha_wvdm * e_beat_ev * q_z_intra * math.exp(-mat.d_z_intra / xi_env_a)

        if mat.dim_type == "3D" or mat.archetype == "Coaxial-Ring":
            xi_z_spacer = xi_env_a
        else:
            aniso_ratio = min(max(mat.eps_z_inter, 1.0) / max(mat.eps_inplane, 1.0), 1.0)
            xi_z_spacer = max(xi_env_a * math.sqrt(aniso_ratio), 0.8)
        j_ev_z_inter = self.alpha_wvdm * e_beat_ev * q_z_inter * math.exp(-mat.d_z_inter / xi_z_spacer)

        # 6. Toroidal magnetic flux-closure coupling |V_Toroidal-Mag| (eV)
        geom_mag = 2.0 if (mat.dim_type == "1D-Chain" or mat.archetype == "Coaxial-Ring") else 1.0
        mu_eff = 1.0 + mat.mag_suscept + 0.25 * soc_clamped
        v_mag_xy = (
            geom_mag
            * MU0_MUB2_OVER_4PI_EV_A3
            * mu_eff
            / ((mat.d_inplane ** 2 + self.r_core_a ** 2) ** 1.5)
        )
        v_mag_z_intra = (
            geom_mag
            * MU0_MUB2_OVER_4PI_EV_A3
            * mu_eff
            / ((mat.d_z_intra ** 2 + self.r_core_a ** 2) ** 1.5)
        )
        v_mag_z_inter = (
            geom_mag
            * MU0_MUB2_OVER_4PI_EV_A3
            * mu_eff
            / ((mat.d_z_inter ** 2 + self.r_core_a ** 2) ** 1.5)
        )

        # 7. Dual-Mode Screened Coulomb Repulsion (Rule 4: Polar static eps_0 stealth + correlated Mott U)
        def v_coulomb_renorm(r_a: float, eps_hf: float) -> float:
            # Dual-mode polar screening: static ferroelectric/para-electric eps_0 suppresses static Coulomb wall
            eps_stat_eff = max(eps_hf, math.sqrt(max(eps_hf, 1.0) * max(mat.static_eps0, eps_hf)))
            q_tf_pocket = 1.15 * ((max(mat.eff_mass_ratio * mat.fermi_energy_ev, 0.02)) ** 0.35)
            # Multi-band metallic background screening floor when carrier occupancy >= 0.25
            q_tf = max(q_tf_pocket, 1.06) if mat.carrier_occupancy >= 0.25 else q_tf_pocket * (mat.carrier_occupancy ** 0.25)
            v_tf = (
                E2_OVER_4PI_EPS0_EV_A
                / (max(eps_stat_eff, 1.0) * math.sqrt(r_a * r_a + self.r_core_a * self.r_core_a))
            ) * math.exp(-q_tf * r_a)
            retardation = 1.0 + 2.2 * math.log(1.0 + mat.fermi_energy_ev / 0.15)
            # Short-range Hubbard/Mott repulsion uses effective mass as a heuristic proxy,
            # with zero penalty at or below 1.02 electron masses.
            corr_mass_excess = max(mat.eff_mass_ratio - 1.02, 0.0)
            v_mott = (
                mott_c
                * (corr_mass_excess / (1.0 + 1.2 * mat.fermi_energy_ev))
                * math.exp(-((r_a / 2.95) ** 2))
            )
            return (v_tf / retardation) + v_mott

        vc_xy = v_coulomb_renorm(mat.d_inplane, mat.eps_inplane)
        vc_z_intra = v_coulomb_renorm(mat.d_z_intra, mat.eps_z_intra)
        vc_z_inter = v_coulomb_renorm(mat.d_z_inter, mat.eps_z_inter)

        # 8. Competing-phase CDW / Peierls & E_hull stability factor
        cdw_factor, cdw_risk = self.compute_cdw_and_hull_stability(mat, max(j_ev_xy, j_ev_z_intra))

        # 9. Superfluid carrier stiffness fraction f_s * carrier_occupancy (Guardrail 7.2)
        n_occ = min(max(mat.carrier_occupancy, 0.01), 1.0)
        f_s = (mat.fermi_energy_ev / (mat.fermi_energy_ev + 0.18 * mat.eff_mass_ratio)) * n_occ

        # Bulk ferromagnetic spin-polarization pair-breaking factor:
        # Singlet subradiant dark-state projection P = (1 - n_i . n_j)/2 vanishes in bulk 3D/2D ferromagnets
        if mat.ferromagnetic_moment_mub >= 0.55 and mat.dim_type != "1D-Chain":
            fm_pair_suppression = max(0.0, 1.0 - (mat.ferromagnetic_moment_mub / 0.65) ** 2)
        else:
            fm_pair_suppression = 1.0

        pair_xy = max(j_ev_xy + v_mag_xy - vc_xy, 0.0) * cdw_factor * fm_pair_suppression
        pair_z_intra = max(j_ev_z_intra + v_mag_z_intra - vc_z_intra, 0.0) * cdw_factor * fm_pair_suppression
        pair_z_inter = max(j_ev_z_inter + v_mag_z_inter - vc_z_inter, 0.0) * cdw_factor * fm_pair_suppression

        k_xy_ev = pair_xy * f_s
        k_z_intra_ev = pair_z_intra * f_s
        k_z_inter_ev = pair_z_inter * f_s

        max_pair_ev = max(pair_xy, pair_z_intra)
        t_star_k = (0.65 * max_pair_ev) / K_B_EV if max_pair_ev > 0.0 else 0.0

        # 10. Pure-WvdM 4 Native Rules Audit
        d_active = min(mat.d_inplane, mat.d_z_intra) if mat.archetype == "Coaxial-Ring" else mat.d_inplane
        reach_ratio = xi_env_a / max(d_active, 0.5)
        rule1_reach = reach_ratio >= 0.85
        rule2_cavity = max(mat.eps_inplane, mat.eps_z_intra) >= 12.0 and max(t_xy, t_z) >= 0.55
        rule3_pinning = (
            mat.n_planes_per_cell >= 2
            or mat.soc_lock_factor >= 0.35
            or mat.archetype in ("Coaxial-Ring", "SOC-Locked")
            or mat.dim_type == "3D"
        )
        j_ref = max(j_ev_xy, j_ev_z_intra)
        vc_ref = vc_xy if j_ev_xy >= j_ev_z_intra else vc_z_intra
        stealth_ratio = (vc_ref / j_ref) if j_ref > 1e-8 else 99.0
        rule4_stealth = stealth_ratio < 0.35
        rules_passed = int(rule1_reach) + int(rule2_cavity) + int(rule3_pinning) + int(rule4_stealth)

        # 11. Coordination-Weighted WMRI (Eliminates 3D Clathrate vs 2D Multilayer Inversion!)
        wmri = self._compute_coordination_wmri(mat, k_xy_ev, k_z_intra_ev, k_z_inter_ev)

        # Guardrail 7.3: Bulk Meissner percolation & ferromagnetic pair-breaking check
        if mat.ferromagnetic_moment_mub >= 0.65 and mat.dim_type != "1D-Chain":
            passes = False
            reason = (
                f"Bulk ferromagnetic spin polarization (M = {mat.ferromagnetic_moment_mub:.2f} mu_B/site) "
                f"destroys singlet subradiant dark-state projection P(n_i, n_j) -> 0."
            )
        elif k_xy_ev <= 1e-6:
            if k_z_intra_ev > 1e-5:
                passes = False
                reason = "Local interlayer dimer pairing only (K_xy = 0); lacks transverse Meissner phase stiffness."
            else:
                passes = False
                reason = "Coulomb repulsion exceeds evanescent locking in active channels (K_eff = 0)."
        elif mat.dim_type == "1D-Chain" and k_z_inter_ev < 1e-6:
            passes = False
            reason = "1D chain fluctuation only without inter-chain transverse stiffness (Guardrail 7.3)."
        else:
            passes = True
            reason = "Positive 3D/quasi-2D percolating phase stiffness; cleared for Stage 3 GPU simulation."

        symmetry = self.infer_pairing_symmetry(mat, k_xy_ev * 1e3, k_z_intra_ev * 1e3)
        loss_grade = self.classify_scattering_loss(
            max(mat.bond_angle_inplane_deg, mat.bond_angle_z_deg)
        )

        return CouplingBreakdown(
            xi_env_a=round(xi_env_a, 3),
            envelope_reach_ratio=round(reach_ratio, 3),
            d_over_xi_inplane=round(mat.d_inplane / xi_env_a, 3),
            waveguide_trans_xy=round(t_xy, 4),
            waveguide_trans_z=round(t_z, 4),
            thermal_cavity_stability=round(f_dw, 4),
            axis_pinning_boost=round(axis_pin_boost, 3),
            coulomb_stealth_ratio=round(min(stealth_ratio, 99.9), 3),
            cdw_stability_factor=cdw_factor,
            cdw_risk_level=cdw_risk,
            scattering_loss_grade=loss_grade,
            q_cavity_xy=round(q_xy, 3),
            q_cavity_z_intra=round(q_z_intra, 3),
            j_ev_xy_mev=round(j_ev_xy * 1e3, 3),
            j_ev_z_intra_mev=round(j_ev_z_intra * 1e3, 3),
            j_ev_z_inter_mev=round(j_ev_z_inter * 1e3, 4),
            v_toroidal_mag_xy_mev=round(v_mag_xy * 1e3, 5),
            v_toroidal_mag_z_mev=round(v_mag_z_intra * 1e3, 5),
            v_coulomb_xy_mev=round(vc_xy * 1e3, 3),
            v_coulomb_z_intra_mev=round(vc_z_intra * 1e3, 3),
            superfluid_fraction_fs=round(f_s, 3),
            k_xy_mev=round(k_xy_ev * 1e3, 3),
            k_z_intra_mev=round(k_z_intra_ev * 1e3, 3),
            k_z_inter_mev=round(k_z_inter_ev * 1e3, 4),
            wmri_score=round(wmri, 3),
            pure_wvdm_rules_passed=rules_passed,
            pairing_symmetry=symmetry,
            pseudogap_t_star_k=round(t_star_k, 1),
            passes_prescreen=passes,
            prescreen_reason=reason,
        )

    @staticmethod
    def _compute_coordination_wmri(
        mat: CrystalMicrocavityParams,
        k_xy_ev: float,
        k_z_intra_ev: float,
        k_z_inter_ev: float,
    ) -> float:
        """Coordination-number & dimensionality-consistent WMRI monotonically aligned with Tc.

        Rubric tiers:
          WMRI < 0.8         -> Normal / non-percolating (< 5 K)
          0.8 <= WMRI < 2.0  -> Low / Medium Tc (5 - 55 K)
          2.0 <= WMRI < 4.5  -> Liquid-nitrogen High-Tc (75 - 165 K)
          WMRI >= 4.5        -> Ultra-High / Near-Room-Temperature (> 200 K)
        """
        if k_xy_ev <= 1e-6:
            return 0.0

        k_xy_mev = k_xy_ev * 1e3
        k_zi_mev = k_z_intra_ev * 1e3
        k_ze_mev = k_z_inter_ev * 1e3

        if mat.dim_type == "3D":
            # Full 3D cage/cubic coordination (Z_tot = Z_xy + Z_z, e.g. 6 for cubic, 12 for clathrate)
            z_tot = max(mat.coord_z_inplane + mat.coord_z_out, 6.0)
            z_factor = math.sqrt(z_tot / 6.0)
            k_3d_eff = ((mat.coord_z_inplane * k_xy_mev + mat.coord_z_out * k_ze_mev) / z_tot) * z_factor
            # In 3D XY, Tc ~ 25.5 K per meV -> WMRI = 4.5 corresponds to ~200 K (~7.8 meV)
            return 0.56 * k_3d_eff

        # Quasi-2D monolayer / bilayer / trilayer (accounting for trilayer inner-plane screening)
        n_p = max(mat.n_planes_per_cell, 1)
        if n_p >= 2:
            lock_frac = k_zi_mev / (k_zi_mev + 0.85 * k_xy_mev)
            # Outer planes = 1.0, inner planes (n_p >= 3) = 0.52 due to electrostatic doping screening
            plane_weights = [1.0 if (p == 0 or p == n_p - 1) else 0.52 for p in range(n_p)]
            avg_plane_w = sum(plane_weights) / float(n_p)
            n_eff = 1.0 + (n_p - 1) * avg_plane_w * 0.82 * lock_frac
        else:
            n_eff = 1.0

        z_xy_factor = mat.coord_z_inplane / 4.0
        aniso_3d = 1.0 + 0.42 * math.sqrt(min(k_ze_mev / max(k_xy_mev, 1e-4), 1.5))
        # In quasi-2D XY, Tc ~ 10.4 K * (n_eff * K_xy * aniso_3d) -> 93 K corresponds to ~9.0 meV -> WMRI ~ 2.9
        return 0.32 * z_xy_factor * n_eff * k_xy_mev * aniso_3d
