"""Statistical mechanics, trilayer screening & dual penetration depth tests for Stage 3."""

import math
from wvdm_sc.benchmarks import get_canonical_benchmarks
from wvdm_sc.kernel import K_B_EV, WvdMPairingKernel
from wvdm_sc.models import CouplingBreakdown, CrystalMicrocavityParams
from wvdm_sc.simulator import WvdMPhaseLockingSimulator


def _dummy_coupling(k_xy_mev: float, k_zi_mev: float, k_ze_mev: float) -> CouplingBreakdown:
    return CouplingBreakdown(
        xi_env_a=3.8,
        envelope_reach_ratio=1.0,
        d_over_xi_inplane=1.0,
        waveguide_trans_xy=1.0,
        waveguide_trans_z=1.0,
        thermal_cavity_stability=0.95,
        axis_pinning_boost=1.0,
        coulomb_stealth_ratio=0.20,
        cdw_stability_factor=1.0,
        cdw_risk_level="Low",
        scattering_loss_grade="Low Loss",
        q_cavity_xy=5.0,
        q_cavity_z_intra=5.0,
        j_ev_xy_mev=k_xy_mev + 1.0,
        j_ev_z_intra_mev=k_zi_mev + 1.0,
        j_ev_z_inter_mev=k_ze_mev,
        v_toroidal_mag_xy_mev=0.002,
        v_toroidal_mag_z_mev=0.002,
        v_coulomb_xy_mev=1.0,
        v_coulomb_z_intra_mev=1.0,
        superfluid_fraction_fs=0.75,
        k_xy_mev=k_xy_mev,
        k_z_intra_mev=k_zi_mev,
        k_z_inter_mev=k_ze_mev,
        wmri_score=3.0,
        pure_wvdm_rules_passed=4,
        pairing_symmetry="d_{x^2-y^2}-wave",
        pseudogap_t_star_k=120.0,
        passes_prescreen=(k_xy_mev > 0.0),
        prescreen_reason="Test",
    )


def test_exact_3d_isotropic_xy_critical_temperature():
    """Verify 3D isotropic XY (J = 1.0 meV, Z=6 cubic) reproduces Tc = 2.202 J / k_B = 25.55 K."""
    sim = WvdMPhaseLockingSimulator()
    mat = CrystalMicrocavityParams(
        name="3D-XY-Exact",
        d_inplane=3.8,
        d_z_intra=3.8,
        d_z_inter=3.8,
        eff_mass_ratio=1.0,
        fermi_energy_ev=1.0,
        eps_inplane=10.0,
        eps_z_intra=10.0,
        eps_z_inter=10.0,
        bond_angle_inplane_deg=180.0,
        bond_angle_z_deg=180.0,
        mag_suscept=0.0,
        n_planes_per_cell=1,
        dim_type="3D",
        coord_z_inplane=4.0,
        coord_z_out=2.0,
    )
    cb = _dummy_coupling(1.0, 1.0, 1.0)
    res = sim.simulate(
        mat, cb, grid_size=(16, 16, 16), temp_range_k=(5.0, 45.0, 41), n_equil=180, n_meas=180
    )
    exact_tc = (2.20184 * 1e-3) / K_B_EV  # 25.55 K
    assert abs(res.predicted_tc_k - exact_tc) <= 2.5
    assert math.isfinite(res.lambda_ab0_nm) and res.lambda_ab0_nm > 0


def test_ybco_and_hg1223_accuracy_and_dual_penetration_depths():
    """Verify YBCO (~93 K, lambda_ab ~ 150 nm < lambda_c) and trilayer Hg-1223 (~134 K)."""
    by_name = {m.name: m for m in get_canonical_benchmarks()}
    kernel = WvdMPairingKernel()
    sim = WvdMPhaseLockingSimulator()

    ybco = by_name["YBCO (YBa2Cu3O7 ruler)"]
    res_ybco = sim.simulate(ybco, kernel.evaluate(ybco), grid_size=(20, 20, 8), n_equil=180, n_meas=180)
    assert 85.0 <= res_ybco.predicted_tc_k <= 101.0, f"YBCO Tc={res_ybco.predicted_tc_k} K"
    assert 125.0 <= res_ybco.lambda_ab0_nm <= 190.0, f"YBCO lambda_ab={res_ybco.lambda_ab0_nm} nm"
    assert res_ybco.lambda_c0_nm > 4.0 * res_ybco.lambda_ab0_nm

    hg = by_name["Hg-1223 (HgBa2Ca2Cu3O8)"]
    res_hg = sim.simulate(hg, kernel.evaluate(hg), grid_size=(20, 20, 12), n_equil=180, n_meas=180)
    assert 122.0 <= res_hg.predicted_tc_k <= 146.0, f"Hg-1223 Tc={res_hg.predicted_tc_k} K"
