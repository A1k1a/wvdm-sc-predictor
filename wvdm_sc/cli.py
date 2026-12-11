"""CLI entrypoint for wvdm-sc-predictor (`wvdm-sc`)."""

import argparse
import sys
import json
from pathlib import Path
from scipy.constants import alpha
from typing import List

from .benchmarks import (
    compute_validation_metrics,
    get_canonical_benchmarks,
    get_holdout_validation_set,
    get_pure_mode_b_blind_manifest,
    scan_la3ni2o7_bond_angle_curve,
)
from .feature_extractor import extract_from_file
from .kernel import WvdMPairingKernel
from .models import CrystalMicrocavityParams
from .report import build_diagnostic_report, format_markdown_report, unresolved_crossing
from .screening import MaterialsProjectScreener
from .simulator import WvdMPhaseLockingSimulator
from .validation_uq import (
    quantify_material_uncertainty,
    run_holdout_antileakage_and_hyperparam_audit,
    run_lofo_cross_validation,
    run_sensitivity_identifiability_audit,
)


def _historical_kernel(args):
    if args.kernel == "alpha-em":
        print("Experimental alpha-EM ablation. Other empirical terms remain.")
        return WvdMPairingKernel(alpha_wvdm=alpha)
    print("Historical empirical v0.7.0 baseline.")
    return WvdMPairingKernel()


def cmd_research(args):
    try:
        if args.method != "pt_mc":
            raise ValueError("Research commands support pt_mc only")
        if args.command == "field-response":
            from .field_response import evaluate
            if args.device not in (None, "cpu"):
                raise ValueError("Field response uses the CPU")
            result = evaluate(json.loads(Path(args.input).read_text(encoding="utf-8")))
        elif args.command == "materials":
            from .evidence import inventory
            result = inventory()
        elif args.command == "compare":
            from .comparison import compare
            result = compare(args.device or "cpu", args.lx, args.lz, args.sweeps)
        else:
            from .physics import evaluate_physics
            if args.device not in (None, "cpu"):
                raise ValueError("Constrained calculations use the CPU")
            result = evaluate_physics(json.loads(Path(args.input).read_text(encoding="utf-8")))
        print(json.dumps(result, indent=2, allow_nan=False))
        return 0
    except (OSError, ValueError) as exc:
        print(f"Unavailable: {exc}", file=sys.stderr)
        return 2


def _run_suite_table(
    title: str,
    materials: List[CrystalMicrocavityParams],
    args: argparse.Namespace,
) -> int:
    kernel = _historical_kernel(args)
    sim = WvdMPhaseLockingSimulator(device=args.device)

    print(
        f"[{title}] Device: {sim.device_str} | "
        f"alpha_WvdM = {kernel.alpha_wvdm} ({args.kernel}) | Method: {args.method}"
    )
    print("-" * 130)
    print(
        f"{'Material System':<30} | {'Archetype':<15} | {'Rules':>5} | {'WMRI':>5} | "
        f"{'K_xy':>5} | {'Pred Tc':>8} | {'Exp Tc':>8} | {'lam_ab0':>8} | {'lam_c0':>9}"
    )
    print("-" * 130)

    preds: List[float] = []
    exps: List[float] = []

    for mat in materials:
        cb = kernel.evaluate(mat)
        res = sim.simulate(
            mat,
            cb,
            grid_size=(args.lx, args.lx, args.lz),
            n_equil=args.sweeps,
            n_meas=args.sweeps,
            method=args.method,
        )
        if mat.exp_tc_k is not None:
            preds.append(res.predicted_tc_k)
            exps.append(mat.exp_tc_k)
            exp_str = f"{mat.exp_tc_k:6.1f} K"
        else:
            exp_str = "  Design"

        lab_str = f"{res.lambda_ab0_nm:5.0f} nm" if res.predicted_tc_k > 0 else "     inf"
        lc_str = (
            f"{res.lambda_c0_nm:6.0f} nm"
            if (res.predicted_tc_k > 0 and res.lambda_c0_nm < 1e6)
            else "      inf"
        )
        tc_display = f"{res.predicted_tc_k:6.1f} K"
        if unresolved_crossing(cb, res):
            tc_display = "unresolved"
            lab_str = lc_str = "n/a"
            print(f"{mat.name}: historical metrics retain the grid endpoint {res.predicted_tc_k:.1f} K")
        rules_str = f"{cb.pure_wvdm_rules_passed}/4"
        print(
            f"{mat.name:<30} | {mat.archetype:<15} | {rules_str:>5} | {cb.wmri_score:5.2f} | "
            f"{cb.k_xy_mev:5.2f} | {tc_display} | {exp_str:>8} | {lab_str:>8} | {lc_str:>9}"
        )
    print("-" * 130)

    if len(exps) >= 3:
        m = compute_validation_metrics(preds, exps)
        print(
            f"Validation Summary (N={int(m['n_systems'])}: {int(m['n_superconductors'])} SC + "
            f"{int(m['n_negative_controls'])} Neg Controls):\n"
            f"  Classification: FPR = {m['false_positive_rate_pct']:.1f}% | "
            f"FNR = {m['false_negative_rate_pct']:.1f}% | Balanced Acc = {m['balanced_accuracy_pct']:.1f}%\n"
            f"  Regression    : All-Sample MAE = {m['mae_k']:.2f} K | "
            f"SC-Only MAE = {m['sc_only_mae_k']:.2f} K | Spearman rho = {m['spearman_rho']:.4f} | R^2 = {m['r2_score']:.4f}"
        )
    return 0


def cmd_benchmark(args: argparse.Namespace) -> int:
    return _run_suite_table(
        "WvdM-SC-Predictor — 15-Entry Benchmark (13 Measured + 2 Theoretical Toy Constructs)",
        get_canonical_benchmarks(),
        args,
    )


def cmd_holdout(args: argparse.Namespace) -> int:
    return _run_suite_table(
        "WvdM-SC-Predictor — 8-System Holdout Validation (13 + 8 = 21 Measured Materials Total)",
        get_holdout_validation_set(),
        args,
    )


def cmd_blind_cif(args: argparse.Namespace) -> int:
    manifest = get_pure_mode_b_blind_manifest()
    from .benchmarks import _resolve_data_file
    repo_root = _resolve_data_file("blind_mode_b_20.json").parent.parent
    kernel = _historical_kernel(args)
    sim = WvdMPhaseLockingSimulator(device=args.device)

    print(
        f"[20-Material Historical CIF (Mode B) stress test] "
        f"Device: {sim.device_str} | alpha_WvdM = {kernel.alpha_wvdm}"
    )
    print("Protocol: Raw .cif crystal files -> extract_from_file() ONLY (zero manual electronic/dielectric inputs)")
    print("-" * 124)
    print(
        f"{'#':>2} | {'Formula':<14} | {'MP ID':<10} | {'SG':<8} | {'Archetype':<15} | "
        f"{'WMRI':>5} | {'Mode-B Tc':>9} | {'Exp Tc':>8} | {'Classification Outcome'}"
    )
    print("-" * 124)

    preds: List[float] = []
    exps: List[float] = []
    for item in manifest["entries"]:
        cif_path = repo_root / item["cif_relpath"]
        mat = extract_from_file(str(cif_path), name=f"{item['formula']} ({item['material_id']})")
        cb = kernel.evaluate(mat)
        res = sim.simulate(
            mat,
            cb,
            grid_size=(args.lx, args.lx, args.lz),
            n_equil=args.sweeps,
            n_meas=args.sweeps,
            method=args.method,
            seed=42,
        )
        pred_tc = float(res.predicted_tc_k)
        exp_tc = float(item["exp_tc_k"])
        preds.append(pred_tc)
        exps.append(exp_tc)

        if unresolved_crossing(cb, res):
            outcome = "Unresolved (endpoint retained for historical scoring)"
        elif exp_tc <= 0.01:
            outcome = "TN (Below cutoff)" if pred_tc <= 1.0 else "FP (False Positive)"
        else:
            outcome = "FN (Missed SC)" if pred_tc <= 1.0 else "TP (Detected SC)"

        print(
            f"{int(item['index']):2d} | {item['formula']:<14} | {item['material_id']:<10} | "
            f"{item['spacegroup']:<8} | {mat.archetype:<15} | {cb.wmri_score:5.2f} | "
            f"{pred_tc:7.1f} K | {exp_tc:6.1f} K | {outcome}"
        )

    print("-" * 124)
    m = compute_validation_metrics(preds, exps)
    det_pairs = [(p, e) for p, e in zip(preds, exps) if e > 0.01 and p > 1.0]
    det_mae = (sum(abs(p - e) for p, e in det_pairs) / len(det_pairs)) if det_pairs else float("nan")
    print(
        f"Pure-CIF Mode-B Summary (N={int(m['n_systems'])}: {int(m['n_superconductors'])} measured SC + "
        f"{int(m['n_negative_controls'])} Hard Non-SC Controls):\n"
        f"  Classification: FPR = {m['false_positive_rate_pct']:.1f}% | "
        f"FNR = {m['false_negative_rate_pct']:.1f}% | Balanced Accuracy = {m['balanced_accuracy_pct']:.1f}%\n"
        f"  Regression    : All-Sample MAE = {m['mae_k']:.2f} K | "
        f"SC-Only MAE (incl. FN) = {m['sc_only_mae_k']:.2f} K | "
        f"Detected-SC MAE = {det_mae:.2f} K | Spearman rho = {m['spearman_rho']:.4f}"
    )
    return 0


def cmd_angle_scan(args: argparse.Namespace) -> int:
    curve = scan_la3ni2o7_bond_angle_curve(
        device=args.device,
        grid_size=(args.lx, args.lx, 8),
        sweeps=args.sweeps,
    )
    print("[La3Ni2O7 Pressure / Apical Bond-Angle Phase Transition Curve (Amam -> I4/mmm)]")
    print("-" * 96)
    print(
        f"{'Apical Angle':>12} | {'Approx P':>9} | {'T_wg(z)':>8} | "
        f"{'K_xy (meV)':>10} | {'K_z,in (meV)':>12} | {'WMRI':>6} | {'Pred Tc':>9} | {'Phase Bar'}"
    )
    print("-" * 96)
    for row in curve:
        bar = "#" * int(round(row["predicted_tc_k"] / 4.0))
        print(
            f"{row['apical_angle_deg']:10.1f} deg | {row['approx_pressure_gpa']:6.1f} GPa | "
            f"{row['waveguide_trans_z']:8.3f} | {row['k_xy_mev']:10.2f} | "
            f"{row['k_z_intra_mev']:12.2f} | {row['wmri']:6.2f} | {row['predicted_tc_k']:7.1f} K | {bar}"
        )
    print("-" * 96)
    return 0


def cmd_predict(args: argparse.Namespace) -> int:
    kernel = _historical_kernel(args)
    sim = WvdMPhaseLockingSimulator(device=args.device)

    if args.uncertainty and (args.kernel != "baseline" or args.method != "pt_mc"):
        print("Legacy uncertainty propagation requires baseline and pt_mc", file=sys.stderr)
        return 2
    if args.cif:
        mats = [extract_from_file(p) for p in args.cif]
    elif args.mp_ids:
        screener = MaterialsProjectScreener(device=args.device)
        mats = screener.fetch_by_material_ids(args.mp_ids)
    else:
        print("Error: Provide either --cif <path ...> or --mp-ids <mp-id ...>", file=sys.stderr)
        return 1

    for mat in mats:
        cb = kernel.evaluate(mat)
        res = sim.simulate(mat, cb, method=args.method)
        rep = build_diagnostic_report(mat, cb, res)
        print(format_markdown_report(rep))
        if getattr(args, "uncertainty", False) and not unresolved_crossing(cb, res):
            uq = quantify_material_uncertainty(
                mat,
                n_samples=args.uq_samples,
                device=args.device,
            )
            print(
                f"\n### Parameter & Calibration Uncertainty Quantification ({uq.input_mode}, M={uq.n_samples})\n"
                f"- UQ reference Tc (separate 16 x 16 x 12 requested grid, alpha=0.00755): {uq.nominal_tc_k:.1f} K\n"
                f"- Scenario median and central 95% range: {uq.median_tc_k:.1f} K  "
                f"[scenario range: {uq.ci95_low_k:.1f} .. {uq.ci95_high_k:.1f} K]  "
                f"(Mean ± SD: {uq.mean_tc_k:.1f} ± {uq.std_tc_k:.1f} K)\n"
                f"- Scenario fraction P(Tc > 1 K): {uq.prob_superconducting_pct:.1f}%  |  "
                f"Scenario fraction P(Tc > 77 K): {uq.prob_above_ln2_77k_pct:.1f}%\n"
                f"- Dominant Uncertainty Driver: {uq.dominant_driver} ({uq.driver_variance_share_pct:.1f}% normalized squared correlation)"
            )
        print("\n" + "=" * 92 + "\n")
    return 0


def cmd_lofo(args: argparse.Namespace) -> int:
    res = run_lofo_cross_validation(
        device=args.device,
        grid_size=(args.lx, args.lx, args.lz),
        sweeps=args.sweeps,
    )
    print(
        f"[6-Fold Leave-One-Family-Out (LOFO) Cross-Validation Across All 21 Measured Systems]\n"
        f"Baseline YBCO-Locked alpha = {res['baseline_alpha']:.6f} | "
        f"Joint All-21 alpha* = {res['joint_all21_alpha']:.6f} | "
        f"LOFO Fold alpha = {res['lofo_alpha_mean']:.6f} ± {res['lofo_alpha_std']:.6f} "
        f"(CV = {res['lofo_alpha_cv_pct']:.2f}%)"
    )
    print("-" * 126)
    print(
        f"{'Held-Out Physical Family':<28} | {'Train':>5} | {'Test(Neg)':>9} | {'Fold alpha*':>11} | "
        f"{'Base MAE':>9} | {'LOFO All':>9} | {'LOFO SC-Only':>12} | {'LOFO FPR':>8}"
    )
    print("-" * 126)
    for f in res["folds"]:
        t_str = f"{f.n_test} ({f.n_test_neg})"
        print(
            f"{f.family:<28} | {f.n_train:>5} | {t_str:>9} | {f.calibrated_alpha:11.6f} | "
            f"{f.baseline_mae_k:7.2f} K | {f.lofo_mae_k:7.2f} K | {f.lofo_sc_only_mae_k:10.2f} K | {f.lofo_fpr_pct:6.1f} %"
        )
    print("-" * 126)
    mb = res["pooled_baseline_metrics"]
    ml = res["pooled_lofo_metrics"]
    print(
        f"Pooled Baseline (alpha=0.00755): FPR={mb['false_positive_rate_pct']:.1f}% | "
        f"All MAE={mb['mae_k']:.2f} K | SC-Only MAE={mb['sc_only_mae_k']:.2f} K | "
        f"Spearman rho={mb['spearman_rho']:.4f} | R^2={mb['r2_score']:.4f}\n"
        f"Pooled Out-of-Family LOFO     : FPR={ml['false_positive_rate_pct']:.1f}% | "
        f"All MAE={ml['mae_k']:.2f} K | SC-Only MAE={ml['sc_only_mae_k']:.2f} K | "
        f"Spearman rho={ml['spearman_rho']:.4f} | R^2={ml['r2_score']:.4f}"
    )
    return 0


def cmd_sensitivity(args: argparse.Namespace) -> int:
    audit = run_sensitivity_identifiability_audit(device=args.device)
    print("[Parameter Sensitivity Elasticity & Multi-Parameter Collinearity Audit]")
    print("-" * 96)
    print(
        f"{'Physical Parameter / Mechanism':<44} | {'Mean dlnTc/dlnP':>16} | "
        f"{'Mean |Elasticity|':>17} | {'Max |Elasticity|':>16}"
    )
    print("-" * 96)
    for row in audit["sensitivities"]:
        print(
            f"{row['parameter']:<44} | {row['mean_elasticity']:+16.3f} | "
            f"{row['mean_abs_elasticity']:17.3f} | {row['max_abs_elasticity']:16.3f}"
        )
    print("-" * 96)
    print(
        f"Collinearity Diagnostic for 4-Param Power Law [alpha_eff = alpha_0 * E_F^a * (m*)^b * eps^c]:\n"
        f"  - Fisher Information Condition Number cond(J^T J) : {audit['power_law_4param_fim_condition_number']:.1f} (Ill-conditioned)\n"
        f"  - Max Pairwise Jacobian Column Cosine Similarity  : {audit['power_law_4param_max_cosine_collinearity']:.4f}\n"
        f"  - Out-of-Family 6-Fold LOFO MAE (1-Param Single α): {audit['lofo_1param_mae_k']:.2f} K\n"
        f"  - Out-of-Family 6-Fold LOFO MAE (4-Param PowerLaw): {audit['lofo_4param_powerlaw_mae_k']:.2f} K (Overfits)"
    )
    return 0


def cmd_audit_leakage(args: argparse.Namespace) -> int:
    rep = run_holdout_antileakage_and_hyperparam_audit(
        n_jitter_trials=args.trials,
        device=args.device,
        grid_size=(args.lx, args.lx, args.lz),
        sweeps=args.sweeps,
    )
    print(
        f"[Part 1/3: 8-Holdout ±{rep['jitter_sigma_pct']:.0f}% Simultaneous Input-Jitter Robustness "
        f"(M={rep['jitter_n_trials']} trials, fixed alpha=0.00755)]"
    )
    print("-" * 100)
    for r in rep["jitter_rows"]:
        print(
            f"{r['name']:<32} | Exp={r['exp_tc_k']:6.1f} K | Mode-A={r['mode_a_tc_k']:6.1f} K | "
            f"Jitter Med={r['jitter_median_tc_k']:6.1f} K [P5={r['jitter_p5_k']:5.1f}, P95={r['jitter_p95_k']:5.1f}] K"
        )
    print("-" * 100)
    print(
        f"Jitter Summary: Median Spearman rho = {rep['jitter_median_spearman_rho']:.4f} "
        f"(P5 = {rep['jitter_p5_spearman_rho']:.4f}) | Max FPR = {rep['jitter_max_fpr_pct']:.1f}% | "
        f"Median SC-Only MAE = {rep['jitter_median_sc_only_mae_k']:.2f} K\n"
    )

    print("[Part 2/3: 8-Holdout Partial input replacement (curated occupancy, magnetism and geometry retained)]")
    print("-" * 100)
    for r in rep["prior_ablation_rows"]:
        print(
            f"{r['name']:<32} | Priors(m*={r['prior_m_eff']:.2f}, EF={r['prior_ef_ev']:.2f}, eps={r['prior_eps']:.1f}) | "
            f"Partial-prior={r['prior_only_tc_k']:6.1f} K | Exp={r['exp_tc_k']:6.1f} K"
        )
    pm = rep["prior_ablation_metrics"]
    print("-" * 100)
    print(
        f"Partial-prior Holdout Summary: FPR = {pm['false_positive_rate_pct']:.1f}% | "
        f"FNR = {pm['false_negative_rate_pct']:.1f}% | Balanced Acc = {pm['balanced_accuracy_pct']:.1f}% | "
        f"Spearman rho = {pm['spearman_rho']:.4f}\n"
    )

    print("[Part 3/3: Fixed Constitutive Hyperparameter Perturbation Matrix Across All 21 Measured Systems]")
    print("-" * 100)
    for r in rep["hyperparameter_perturbation_rows"]:
        print(
            f"{r['perturbation']:<50} | FPR={r['fpr_pct']:4.1f}% | R^2={r['r2_score']:.4f} | "
            f"All MAE={r['all_mae_k']:5.2f} K | SC-Only MAE={r['sc_only_mae_k']:5.2f} K"
        )
    print("-" * 100)
    return 0


def cmd_screen(args: argparse.Namespace) -> int:
    screener = MaterialsProjectScreener(device=args.device)
    reports = screener.screen_pure_wvdm_candidates(
        target_mode=args.target,
        elements=args.elements,
        spacegroup_symbol=args.spacegroup,
        band_gap_max=args.max_gap,
        e_hull_max=args.max_ehull,
        max_candidates=args.limit,
        wmri_threshold=args.min_wmri,
        exclude_3d_cu_ni_fe=args.exclude_cu_ni_fe,
    )
    print(
        f"[Historical empirical screening] Target={args.target} | Exclude Cu/Ni/Fe={args.exclude_cu_ni_fe} | "
        f"Returned {len(reports)} candidate(s):\n"
    )
    for rep in reports:
        print(format_markdown_report(rep))
        print("\n" + "=" * 92 + "\n")
    return 0


def main(argv: List[str] = None) -> int:
    parser = argparse.ArgumentParser(description="Use materials, physics-constrained and field-response for independent physical inputs. Other commands evaluate historical empirical models.")
    parser.add_argument("--device", default=None, help="Torch device (cuda, cpu)")
    parser.add_argument("--method", default="pt_mc", choices=["pt_mc", "langevin"])
    sub = parser.add_subparsers(dest="command", required=True)

    p_bench = sub.add_parser("benchmark", help="Run historical empirical benchmark suite")
    p_bench.add_argument("--lx", type=int, default=16)
    p_bench.add_argument("--lz", type=int, default=12)
    p_bench.add_argument("--sweeps", type=int, default=140)
    p_bench.set_defaults(func=cmd_benchmark)

    p_hold = sub.add_parser("holdout", help="Run historical eight-system holdout")
    p_hold.add_argument("--lx", type=int, default=16)
    p_hold.add_argument("--lz", type=int, default=12)
    p_hold.add_argument("--sweeps", type=int, default=140)
    p_hold.set_defaults(func=cmd_holdout)

    p_bcif = sub.add_parser("blind-cif", help="Run 20-material locked-code pure-CIF (Mode B) adversarial blind benchmark")
    p_bcif.add_argument("--lx", type=int, default=16)
    p_bcif.add_argument("--lz", type=int, default=12)
    p_bcif.add_argument("--sweeps", type=int, default=140)
    p_bcif.set_defaults(func=cmd_blind_cif)

    p_ang = sub.add_parser("angle-scan", help="Simulate La3Ni2O7 pressure / apical bond-angle phase diagram")
    p_ang.add_argument("--lx", type=int, default=16)
    p_ang.add_argument("--sweeps", type=int, default=140)
    p_ang.set_defaults(func=cmd_angle_scan)

    p_pred = sub.add_parser("predict", help="Estimate Tc with the historical empirical kernel from CIF/POSCAR or Materials Project IDs")
    source = p_pred.add_mutually_exclusive_group(required=True)
    source.add_argument("--cif", nargs="+", help="One or more CIF / POSCAR structure file paths")
    source.add_argument("--mp-ids", nargs="+", help="One or more Materials Project IDs (e.g. mp-20674)")
    p_pred.add_argument("--uncertainty", action="store_true", help="Run Monte Carlo parameter + calibration UQ")
    p_pred.add_argument("--uq-samples", type=int, default=250, help="Number of Monte Carlo UQ draws (default: 250)")
    p_pred.set_defaults(func=cmd_predict)

    p_lofo = sub.add_parser("lofo", help="Run 6-Fold Leave-One-Family-Out (LOFO) cross-validation across 21 systems")
    p_lofo.add_argument("--lx", type=int, default=16)
    p_lofo.add_argument("--lz", type=int, default=12)
    p_lofo.add_argument("--sweeps", type=int, default=140)
    p_lofo.set_defaults(func=cmd_lofo)

    p_sens = sub.add_parser("sensitivity", help="Run parameter sensitivity & 4-param collinearity audit")
    p_sens.set_defaults(func=cmd_sensitivity)

    p_aud = sub.add_parser(
        "audit-leakage",
        help="Run 8-holdout ±15%% input-jitter test, partial input ablation & hyperparameter perturbation matrix",
    )
    p_aud.add_argument("--trials", type=int, default=100)
    p_aud.add_argument("--lx", type=int, default=14)
    p_aud.add_argument("--lz", type=int, default=10)
    p_aud.add_argument("--sweeps", type=int, default=110)
    p_aud.set_defaults(func=cmd_audit_leakage)

    p_scr = sub.add_parser("screen", help="Historical empirical Materials Project screening")
    p_scr.add_argument(
        "--target",
        default="all",
        choices=["all", "polar", "coaxial", "soc", "classic"],
        help="Pure-WvdM target archetype family (default: all non-traditional targets)",
    )
    p_scr.add_argument("--elements", nargs="+", default=None, help="Optional explicit element filter")
    p_scr.add_argument("--spacegroup", default=None, help="Optional spacegroup filter")
    p_scr.add_argument("--max-gap", type=float, default=0.25)
    p_scr.add_argument("--max-ehull", type=float, default=0.035)
    p_scr.add_argument("--min-wmri", type=float, default=0.75)
    p_scr.add_argument("--limit", type=int, default=8)
    p_scr.add_argument("--exclude-cu-ni-fe", action="store_true", default=True)
    p_scr.add_argument("--include-cu-ni-fe", dest="exclude_cu_ni_fe", action="store_false")
    p_scr.set_defaults(func=cmd_screen)

    for command in (p_bench, p_hold, p_bcif, p_pred):
        command.add_argument("--kernel", choices=["baseline", "alpha-em"], default="baseline",
                             help="Historical empirical controls only")
    sub.add_parser("materials", help="Audit independent inputs, sources and missing coverage").set_defaults(func=cmd_research)
    comparison = sub.add_parser("compare", help="Paired historical controls and six-family LOFO as JSON")
    comparison.add_argument("--lx", type=int, default=12)
    comparison.add_argument("--lz", type=int, default=8)
    comparison.add_argument("--sweeps", type=int, default=90)
    comparison.set_defaults(func=cmd_research)
    field = sub.add_parser("field-response", help="Evaluate binding and twist curvature from supplied energies")
    field.add_argument("input", help="JSON energy data, see docs/FIELD_RESPONSE.md")
    field.set_defaults(func=cmd_research)
    physical = sub.add_parser("physics-constrained", help="Independent physical inputs, no empirical fallback")
    physical.add_argument("input", help="JSON input with units and provenance, see docs/PHYSICS_AUDIT.md")
    physical.set_defaults(func=cmd_research)

    parsed = parser.parse_args(argv)
    if parsed.command not in {"field-response", "physics-constrained", "materials", "compare", "benchmark", "holdout", "blind-cif", "predict"}:
        print("Historical empirical model. Interpret results as retrospective diagnostics.", file=sys.stderr)
    return parsed.func(parsed)


if __name__ == "__main__":
    raise SystemExit(main())
