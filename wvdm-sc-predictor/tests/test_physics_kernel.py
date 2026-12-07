"""Unit tests for Stage 2 Pure-WvdM effective pairing kernel and 4-rule native filter."""

import math
from wvdm_sc.benchmarks import get_canonical_benchmarks
from wvdm_sc.kernel import ALPHA_WVDM_CALIBRATED, WvdMPairingKernel
from wvdm_sc.models import CrystalMicrocavityParams


def test_single_global_calibration_constant():
    kernel = WvdMPairingKernel()
    assert math.isclose(kernel.alpha_wvdm, ALPHA_WVDM_CALIBRATED, rel_tol=1e-9)


def test_benchmarks_json_has_literature_citations():
    benchmarks = get_canonical_benchmarks()
    assert len(benchmarks) == 15
    for mat in benchmarks:
        assert len(mat.citations) >= 1, f"{mat.name} missing literature citation in data/benchmarks.json"


def test_negative_controls_eliminated_by_prescreen():
    kernel = WvdMPairingKernel()
    by_name = {m.name: m for m in get_canonical_benchmarks()}

    for neg_name in [
        "Cu (FCC normal metal)",
        "Au (FCC noble metal)",
        "La3Ni2O7 (Ambient, Amam)",
    ]:
        cb = kernel.evaluate(by_name[neg_name])
        assert not cb.passes_prescreen, f"{neg_name} should fail Stage 2 prescreen"
        assert cb.k_xy_mev == 0.0
        assert cb.wmri_score == 0.0


def test_wmri_3d_coordination_eliminates_lah10_vs_hg1223_inversion():
    """Verify 3D Z=12 clathrate LaH10 scores strictly higher WMRI than quasi-2D trilayer Hg-1223."""
    kernel = WvdMPairingKernel()
    by_name = {m.name: m for m in get_canonical_benchmarks()}
    cb_hg = kernel.evaluate(by_name["Hg-1223 (HgBa2Ca2Cu3O8)"])
    cb_lah = kernel.evaluate(by_name["LaH10 (170 GPa clathrate)"])

    assert cb_lah.wmri_score > cb_hg.wmri_score, (
        f"Expected LaH10 WMRI ({cb_lah.wmri_score}) > Hg-1223 WMRI ({cb_hg.wmri_score})"
    )


def test_pure_wvdm_three_nontraditional_archetypes_active():
    """Verify Polar-Slab, Coaxial-Ring, and SOC-Locked archetypes pass prescreen without Cu/Ni/Fe."""
    kernel = WvdMPairingKernel()
    by_name = {m.name: m for m in get_canonical_benchmarks()}

    for target_name in [
        "LaO0.5F0.5BiS2 (Target-1 Polar)",
        "CaC6 (Target-2 Coaxial Ring)",
        "CsV3Sb5 (Target-3 SOC Kagome)",
    ]:
        cb = kernel.evaluate(by_name[target_name])
        assert cb.passes_prescreen, f"{target_name} should pass Pure-WvdM prescreen"
        assert cb.pure_wvdm_rules_passed >= 3


def test_1d_isolated_chain_blocked_by_meissner_guardrail():
    kernel = WvdMPairingKernel()
    isolated_chain = CrystalMicrocavityParams(
        name="Isolated-1D-Chain",
        d_inplane=3.60,
        d_z_intra=14.0,
        d_z_inter=14.0,
        eff_mass_ratio=1.8,
        fermi_energy_ev=1.1,
        eps_inplane=24.0,
        eps_z_intra=2.0,
        eps_z_inter=2.0,
        bond_angle_inplane_deg=180.0,
        bond_angle_z_deg=110.0,
        mag_suscept=1.5,
        n_planes_per_cell=1,
        dim_type="1D-Chain",
    )
    cb = kernel.evaluate(isolated_chain)
    assert cb.k_xy_mev > 0.0
    assert cb.k_z_inter_mev < 1e-3
    assert not cb.passes_prescreen
    assert "1D chain" in cb.prescreen_reason
