"""CLI entrypoint for wvdm-sc-predictor v0.4 (`wvdm-sc`)."""

import argparse
import sys
from typing import List

from .benchmarks import (
    compute_validation_metrics,
    get_canonical_benchmarks,
    get_holdout_validation_set,
    scan_la3ni2o7_bond_angle_curve,
)
from .feature_extractor import extract_from_file
from .kernel import WvdMPairingKernel
from .models import CrystalMicrocavityParams
from .report import build_diagnostic_report, format_markdown_report
from .screening import MaterialsProjectScreener
from .simulator import WvdMPhaseLockingSimulator


def _run_suite_table(
    title: str,
    materials: List[CrystalMicrocavityParams],
    args: argparse.Namespace,
) -> int:
    kernel = WvdMPairingKernel()
    sim = WvdMPhaseLockingSimulator(device=args.device)

    print(
        f"[{title}] Device: {sim.device_str} | "
        f"alpha_WvdM = {kernel.alpha_wvdm} (YBCO-locked) | Method: {args.method}"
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
        rules_str = f"{cb.pure_wvdm_rules_passed}/4"
        print(
            f"{mat.name:<30} | {mat.archetype:<15} | {rules_str:>5} | {cb.wmri_score:5.2f} | "
            f"{cb.k_xy_mev:5.2f} | {res.predicted_tc_k:6.1f} K | {exp_str:>8} | {lab_str:>8} | {lc_str:>9}"
        )
    print("-" * 130)

    if len(exps) >= 3:
        m = compute_validation_metrics(preds, exps)
        print(
            f"Validation Summary (N={int(m['n_systems'])} measured, {int(m['n_negative_controls'])} negative controls): "
            f"FPR = {m['false_positive_rate_pct']:.1f}% | Spearman rho = {m['spearman_rho']:.4f} | "
            f"MAE = {m['mae_k']:.1f} K | R^2 = {m['r2_score']:.4f}"
        )
    return 0


def cmd_benchmark(args: argparse.Namespace) -> int:
    return _run_suite_table("WvdM-SC-Predictor v0.4 — Benchmark Set", get_canonical_benchmarks(), args)


def cmd_holdout(args: argparse.Namespace) -> int:
    return _run_suite_table(
        "WvdM-SC-Predictor v0.4 — Out-of-Sample Holdout Validation",
        get_holdout_validation_set(),
        args,
    )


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
    kernel = WvdMPairingKernel()
    sim = WvdMPhaseLockingSimulator(device=args.device)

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
        print("\n" + "=" * 92 + "\n")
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
        f"[Pure-WvdM Discovery] Target={args.target} | Exclude Cu/Ni/Fe={args.exclude_cu_ni_fe} | "
        f"Returned {len(reports)} candidate(s):\n"
    )
    for rep in reports:
        print(format_markdown_report(rep))
        print("\n" + "=" * 92 + "\n")
    return 0


def main(argv: List[str] = None) -> int:
    parser = argparse.ArgumentParser(description="wvdm-sc-predictor v0.4 CLI")
    parser.add_argument("--device", default=None, help="Torch device (cuda, cpu)")
    parser.add_argument("--method", default="pt_mc", choices=["pt_mc", "langevin"])
    sub = parser.add_subparsers(dest="command", required=True)

    p_bench = sub.add_parser("benchmark", help="Run 15-system literature-cited benchmark suite")
    p_bench.add_argument("--lx", type=int, default=16)
    p_bench.add_argument("--lz", type=int, default=12)
    p_bench.add_argument("--sweeps", type=int, default=140)
    p_bench.set_defaults(func=cmd_benchmark)

    p_hold = sub.add_parser("holdout", help="Run 8-system out-of-sample holdout blind validation")
    p_hold.add_argument("--lx", type=int, default=16)
    p_hold.add_argument("--lz", type=int, default=12)
    p_hold.add_argument("--sweeps", type=int, default=140)
    p_hold.set_defaults(func=cmd_holdout)

    p_ang = sub.add_parser("angle-scan", help="Simulate La3Ni2O7 pressure / apical bond-angle phase diagram")
    p_ang.add_argument("--lx", type=int, default=16)
    p_ang.add_argument("--sweeps", type=int, default=140)
    p_ang.set_defaults(func=cmd_angle_scan)

    p_pred = sub.add_parser("predict", help="Predict Tc from CIF/POSCAR files or Materials Project IDs")
    p_pred.add_argument("--cif", nargs="+", help="One or more CIF / POSCAR structure file paths")
    p_pred.add_argument("--mp-ids", nargs="+", help="One or more Materials Project IDs (e.g. mp-20674)")
    p_pred.set_defaults(func=cmd_predict)

    p_scr = sub.add_parser("screen", help="Element-agnostic Pure-WvdM Materials Project discovery scan")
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

    parsed = parser.parse_args(argv)
    return parsed.func(parsed)


if __name__ == "__main__":
    raise SystemExit(main())
