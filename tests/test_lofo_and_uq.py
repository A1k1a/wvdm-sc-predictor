"""Unit tests for 6-Fold Leave-One-Family-Out (LOFO) cross-validation, sensitivity audit, and UQ."""

from pathlib import Path

from wvdm_sc.feature_extractor import extract_from_file
from wvdm_sc.validation_uq import (
    FAMILY_ORDER,
    assign_physical_family,
    get_all_measured_systems,
    quantify_material_uncertainty,
    run_holdout_antileakage_and_hyperparam_audit,
    run_lofo_cross_validation,
    run_sensitivity_identifiability_audit,
)


def test_disjoint_six_family_partition_no_leakage():
    mats = get_all_measured_systems()
    assert len(mats) == 21

    by_fam = {f: [] for f in FAMILY_ORDER}
    for m in mats:
        fam = assign_physical_family(m)
        assert fam in by_fam
        by_fam[fam].append(m)

    # Every family must be non-empty and sum to 21
    assert sum(len(v) for v in by_fam.values()) == 21
    assert all(len(v) >= 2 for v in by_fam.values())

    # Homologous negative controls must sit inside their own family (zero threshold leakage)
    ni_names = " ".join(m.name for m in by_fam["Nickelates"])
    assert "Ambient" in ni_names and "15 GPa" in ni_names and "La2NiO4" in ni_names

    cu_names = " ".join(m.name for m in by_fam["Cuprates"])
    assert "La2CuO4" in cu_names and "YBCO" in cu_names

    fe_names = " ".join(m.name for m in by_fam["Iron-Pnictide-Chalcogenide"])
    assert "Fe (" in fe_names and "FeSe" in fe_names


def test_lofo_cross_validation_generalization_and_zero_fpr():
    res = run_lofo_cross_validation(grid_size=(12, 12, 8), sweeps=90)
    assert len(res["folds"]) == 6
    # Parameter stability across 6 held-out crystal families: CV < 8%
    assert res["lofo_alpha_cv_pct"] < 8.0
    # Strict zero false-positive rate across all held-out negative controls
    assert res["pooled_lofo_metrics"]["false_positive_rate_pct"] == 0.0
    # Strong out-of-family blind generalization across 0..250 K
    assert res["pooled_lofo_metrics"]["r2_score"] >= 0.92
    assert res["pooled_lofo_metrics"]["spearman_rho"] >= 0.92


def test_sensitivity_and_powerlaw_collinearity_audit():
    audit = run_sensitivity_identifiability_audit(grid_size=(12, 12, 8), sweeps=80)
    assert len(audit["sensitivities"]) == 5
    # 4-parameter power-law Fisher Information matrix is ill-conditioned
    assert audit["power_law_4param_fim_condition_number"] > 20.0
    # 1-parameter model generalizes better or comparably on out-of-family LOFO
    assert audit["lofo_1param_mae_k"] <= audit["lofo_4param_powerlaw_mae_k"] + 1.5


def test_mode_aware_uncertainty_quantification():
    repo_root = Path(__file__).resolve().parent.parent
    cu_mat = extract_from_file(str(repo_root / "examples" / "cifs" / "01_Cu_FCC_normal_metal.cif"))
    ybco_mat = extract_from_file(str(repo_root / "examples" / "cifs" / "03_YBa2Cu3O7_bilayer_cuprate.cif"))

    uq_cu = quantify_material_uncertainty(cu_mat, n_samples=120)
    assert uq_cu.median_tc_k == 0.0
    assert uq_cu.prob_superconducting_pct == 0.0

    uq_b = quantify_material_uncertainty(ybco_mat, n_samples=160, mode_override="B")
    uq_a = quantify_material_uncertainty(ybco_mat, n_samples=160, mode_override="A")
    assert uq_b.ci95_low_k <= uq_b.median_tc_k <= uq_b.ci95_high_k
    assert uq_b.prob_superconducting_pct > 95.0
    # Mode B structure-only prior uncertainty must produce a wider 95% CI than Mode A DFT/literature uncertainty
    assert (uq_b.ci95_high_k - uq_b.ci95_low_k) > (uq_a.ci95_high_k - uq_a.ci95_low_k)


def test_holdout_jitter_prior_ablation_and_hyperparam_perturbation():
    rep = run_holdout_antileakage_and_hyperparam_audit(
        n_jitter_trials=40,
        grid_size=(12, 12, 8),
        sweeps=70,
    )
    # 1. Under ±15% simultaneous input noise, negative controls never false-trigger and rank correlation holds
    assert rep["jitter_max_fpr_pct"] == 0.0
    assert rep["jitter_median_spearman_rho"] >= 0.85

    # 2. Replacing all literature electronic numbers on Holdout-8 with generic species priors preserves 0% FPR & 0% FNR
    pm = rep["prior_ablation_metrics"]
    assert pm["false_positive_rate_pct"] == 0.0
    assert pm["false_negative_rate_pct"] == 0.0
    assert pm["spearman_rho"] >= 0.75

    # 3. Across all ±17%..±30% constitutive hyperparameter swings, FPR remains 0.0% and R^2 >= 0.88
    for row in rep["hyperparameter_perturbation_rows"]:
        assert row["fpr_pct"] == 0.0
        assert row["r2_score"] >= 0.88
