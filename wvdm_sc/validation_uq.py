"""Statistical Validation V2 & Uncertainty Quantification Engine (`wvdm_sc.validation_uq`).

Preserves the single-parameter YBCO baseline (`ALPHA_WVDM_CALIBRATED = 0.00755`) completely
intact while adding three publication-grade statistical validation pillars:

1. **6-Fold Leave-One-Family-Out (LOFO) Cross-Validation**:
   Partitions all 21 measured systems (13 benchmark + 8 holdout, including 6 negative controls)
   into 6 strictly disjoint physical families, grouping homologous negative controls with their
   parent family (e.g., ambient tilted `La3Ni2O7` and `La2NiO4` held out together with 15 GPa
   `La3Ni2O7`) to eliminate threshold data leakage. Optimizes the single global coupling `alpha`
   on the remaining 5 families via a log-balanced + false-positive-margin loss, and evaluates
   generalization on the held-out family using the full 3D Parallel-Tempering XY Monte Carlo solver.

2. **Parameter Sensitivity & Identifiability / Collinearity Audit**:
   Computes normalized log-elasticities across `WvdMPairingKernel` mechanisms and evaluates the
   Fisher Information / Jacobian condition number of a 4-parameter power-law expansion
   `alpha_eff = alpha_0 * (E_F)^a * (m*)^b * (eps)^c`, proving mathematically why single-parameter
   calibration avoids severe collinearity and out-of-family overfitting.

3. **Mode-Aware Bayesian / Monte Carlo Uncertainty Quantification (UQ)**:
   Propagates parameter and calibration uncertainties (`±6-8%` in Mode A literature/DFT mode;
   `±18-20%` log-normal electronic/dielectric prior uncertainty in Mode B structure-only mode)
   across `M = 250` draws to report `Tc_median`, 95% credible intervals `[P2.5, P97.5]`,
   superconducting probability `P(Tc > 1 K)`, liquid-nitrogen probability `P(Tc > 77 K)`,
   and the dominant uncertainty driver for targeted DFPT/ARPES follow-up.
"""

from dataclasses import dataclass, replace
import math
from typing import Callable, Dict, List, Optional, Tuple
import numpy as np
from scipy.optimize import minimize

from .benchmarks import (
    compute_validation_metrics,
    get_canonical_benchmarks,
    get_holdout_validation_set,
)
from .feature_extractor import SPECIES_ELECTRONIC_PRIORS
from .kernel import (
    ALPHA_WVDM_CALIBRATED,
    E2_OVER_4PI_EPS0_EV_A,
    K_B_EV,
    MU0_MUB2_OVER_4PI_EV_A3,
    WvdMPairingKernel,
)
from .models import CouplingBreakdown, CrystalMicrocavityParams
from .simulator import WvdMPhaseLockingSimulator

FAMILY_ORDER: List[str] = [
    "Cuprates",
    "Nickelates",
    "Iron-Pnictide-Chalcogenide",
    "Polyhydride-Clathrates",
    "Covalent-Boride-Carbon-A15",
    "Polar-Kagome-SimpleMetal",
]


@dataclass
class LOFOFoldResult:
    """Out-of-family blind generalization result for one held-out crystal family."""

    family: str
    n_train: int
    n_test: int
    n_test_neg: int
    calibrated_alpha: float
    baseline_mae_k: float
    lofo_mae_k: float
    baseline_sc_only_mae_k: float
    lofo_sc_only_mae_k: float
    baseline_rmse_k: float
    lofo_rmse_k: float
    lofo_fpr_pct: float
    material_predictions: List[Dict[str, float | str]]


@dataclass
class UncertaintySummary:
    """Monte Carlo parameter + calibration uncertainty distribution for one crystal."""

    material_name: str
    formula: str
    input_mode: str
    n_samples: int
    nominal_tc_k: float
    median_tc_k: float
    mean_tc_k: float
    std_tc_k: float
    ci95_low_k: float
    ci95_high_k: float
    iqr25_k: float
    iqr75_k: float
    prob_superconducting_pct: float
    prob_above_ln2_77k_pct: float
    dominant_driver: str
    driver_variance_share_pct: float


def assign_physical_family(mat: CrystalMicrocavityParams) -> str:
    """Assign each measured system to one of 6 strictly disjoint physical families.

    Homologous negative controls (e.g. `La2CuO4` for Cuprates, `La2NiO4` and ambient `La3Ni2O7`
    for Nickelates, `Fe` for Iron-based) are grouped with their parent family so zero family
    threshold information leaks across train/test splits during LOFO cross-validation.
    """
    tag = f"{mat.formula or ''} {mat.name}"
    if any(k in tag for k in ["CuO4", "Cu2O8", "Cu3O7", "YBCO", "LSCO", "Bi-2212", "Hg-1223", "La2CuO4"]):
        return "Cuprates"
    if any(k in tag for k in ["Ni2O7", "NiO4"]):
        return "Nickelates"
    if any(k in tag for k in ["FeSe", "Fe2As2"]) or mat.formula == "Fe":
        return "Iron-Pnictide-Chalcogenide"
    if any(k in tag for k in ["LaH10", "H3S"]):
        return "Polyhydride-Clathrates"
    if any(k in tag for k in ["MgB2", "CaC6", "Nb3Sn"]):
        return "Covalent-Boride-Carbon-A15"
    return "Polar-Kagome-SimpleMetal"


def get_all_measured_systems() -> List[CrystalMicrocavityParams]:
    """Return all 21 measured systems (13 benchmark + 8 holdout, excluding unmeasured designs)."""
    bench = [m for m in get_canonical_benchmarks() if m.exp_tc_k is not None]
    hold = [m for m in get_holdout_validation_set() if m.exp_tc_k is not None]
    return bench + hold


def analytical_xy_tc_surrogate_k(
    mat: CrystalMicrocavityParams,
    cb: CouplingBreakdown,
) -> float:
    """Smooth Lawrence-Doniach / 3D-XY critical-temperature surrogate (in K).

    Used strictly as a control-variate scaling function anchored to the exact 3D Parallel-Tempering
    Monte Carlo simulation at nominal parameters, eliminating stochastic MC jitter during 1D `alpha`
    optimization and 250-draw UQ propagation while preserving exact zero-coupling thresholds.
    """
    if not cb.passes_prescreen or cb.k_xy_mev <= 1e-6:
        return 0.0

    k_xy_ev = cb.k_xy_mev * 1e-3
    k_zi_ev = cb.k_z_intra_mev * 1e-3
    k_ze_ev = cb.k_z_inter_mev * 1e-3

    if mat.dim_type == "3D":
        z_xy = max(mat.coord_z_inplane, 1.0)
        z_z = max(mat.coord_z_out, 1.0)
        k_bar_ev = (z_xy * k_xy_ev + 0.5 * z_z * (k_zi_ev + k_ze_ev)) / 6.0
        return (2.20184 * k_bar_ev) / K_B_EV

    coord_scale = mat.coord_z_inplane / 4.0
    k_xy_sim = k_xy_ev * coord_scale

    # Trilayer/multilayer inner-plane underdoping factor matches WvdMPhaseLockingSimulator
    n_p = max(int(mat.n_planes_per_cell), 1)
    plane_factor = ((2.0 + 0.52 * (n_p - 2)) / n_p) if n_p >= 3 else 1.0

    # Intra-multilayer locking + logarithmic Lawrence-Doniach inter-cell enhancement
    bilayer_gain = 1.0 + (0.78 * min(n_p - 1, 2) * k_zi_ev) / max(k_xy_sim + k_zi_ev, 1e-9)
    log_denom = math.log(2.2 + k_xy_sim / max(k_ze_ev, 1e-5 * k_xy_sim))
    ld_3d_boost = 1.0 + (1.15 / max(log_denom, 0.75)) if k_ze_ev > 1e-7 else 1.0

    k_eff_ev = 0.893 * k_xy_sim * plane_factor * bilayer_gain * ld_3d_boost
    return k_eff_ev / K_B_EV


def _build_control_variate_anchors(
    materials: List[CrystalMicrocavityParams],
    sim: WvdMPhaseLockingSimulator,
    grid_size: Tuple[int, int, int] = (16, 16, 12),
    sweeps: int = 140,
) -> Tuple[Dict[str, float], Dict[str, float]]:
    """Anchor analytical XY scaling to exact 3D PTMC simulation at baseline alpha = 0.00755."""
    base_kernel = WvdMPairingKernel(alpha_wvdm=ALPHA_WVDM_CALIBRATED)
    anchors: Dict[str, float] = {}
    base_mc_tcs: Dict[str, float] = {}
    for m in materials:
        cb0 = base_kernel.evaluate(m)
        sur0 = analytical_xy_tc_surrogate_k(m, cb0)
        if sur0 > 0.2:
            mc0 = float(
                sim.simulate(
                    m, cb0, grid_size=grid_size, n_equil=sweeps, n_meas=sweeps, seed=42
                ).predicted_tc_k
            )
            base_mc_tcs[m.name] = mc0
            anchors[m.name] = (mc0 / sur0) if mc0 > 0.0 else 1.0
        else:
            base_mc_tcs[m.name] = 0.0
            anchors[m.name] = 1.0
    return anchors, base_mc_tcs


def regularized_joint_loss(
    alpha: float,
    train_mats: List[CrystalMicrocavityParams],
    anchors: Dict[str, float],
    t0_k: float = 10.0,
    lambda_fp: float = 5.0,
    lambda_margin: float = 2.0,
) -> float:
    """Balanced log-ratio superconductor loss + negative-control false-positive & margin penalty."""
    kernel = WvdMPairingKernel(alpha_wvdm=float(alpha))
    pos_losses: List[float] = []
    fp_penalty = 0.0
    margin_penalty = 0.0

    for m in train_mats:
        cb = kernel.evaluate(m)
        pred_tc = anchors.get(m.name, 1.0) * analytical_xy_tc_surrogate_k(m, cb)
        exp_tc = float(m.exp_tc_k or 0.0)

        if exp_tc > 0.05:
            log_err = math.log((pred_tc + t0_k) / (exp_tc + t0_k))
            pos_losses.append(log_err * log_err)
        else:
            fp_penalty += pred_tc * pred_tc
            # Smooth Coulomb safety-margin hinge (keeps negative controls >=8% below pairing cliff)
            if m.ferromagnetic_moment_mub < 0.55 and m.carrier_occupancy >= 0.20:
                j_tot_xy = cb.j_ev_xy_mev + cb.v_toroidal_mag_xy_mev
                excess_xy = max(0.0, j_tot_xy - 0.92 * cb.v_coulomb_xy_mev)
                margin_penalty += excess_xy * excess_xy

    mean_pos = float(np.mean(pos_losses)) if pos_losses else 0.0
    return mean_pos + lambda_fp * fp_penalty + lambda_margin * margin_penalty


def calibrate_single_alpha(
    train_mats: List[CrystalMicrocavityParams],
    anchors: Dict[str, float],
    alpha_bounds: Tuple[float, float] = (0.0055, 0.0100),
    n_grid: int = 451,
) -> float:
    """Find the global-minimum single parameter `alpha*` on `train_mats`."""
    grid = np.linspace(alpha_bounds[0], alpha_bounds[1], n_grid)
    losses = np.array([regularized_joint_loss(float(a), train_mats, anchors) for a in grid])
    best_idx = int(np.argmin(losses))
    # Local parabolic refinement around best grid point
    lo = grid[max(0, best_idx - 2)]
    hi = grid[min(n_grid - 1, best_idx + 2)]
    fine = np.linspace(lo, hi, 81)
    fine_losses = [regularized_joint_loss(float(a), train_mats, anchors) for a in fine]
    return round(float(fine[int(np.argmin(fine_losses))]), 6)


def run_lofo_cross_validation(
    device: Optional[str] = None,
    grid_size: Tuple[int, int, int] = (16, 16, 12),
    sweeps: int = 140,
) -> Dict[str, object]:
    """Execute 6-Fold Leave-One-Family-Out cross-validation across all 21 measured systems.

    Outer-loop test predictions are always evaluated using the full 3D Parallel-Tempering
    Monte Carlo solver (`WvdMPhaseLockingSimulator.simulate`) with fixed Common Random Numbers.
    """
    sim = WvdMPhaseLockingSimulator(device=device)
    all_mats = get_all_measured_systems()
    anchors, base_mc_tcs = _build_control_variate_anchors(all_mats, sim, grid_size=grid_size, sweeps=sweeps)
    alpha_joint_all = calibrate_single_alpha(all_mats, anchors)

    fold_results: List[LOFOFoldResult] = []
    pooled_exp: List[float] = []
    pooled_base_pred: List[float] = []
    pooled_lofo_pred: List[float] = []

    for fam in FAMILY_ORDER:
        train_mats = [m for m in all_mats if assign_physical_family(m) != fam]
        test_mats = [m for m in all_mats if assign_physical_family(m) == fam]
        if not test_mats:
            continue

        alpha_fold = calibrate_single_alpha(train_mats, anchors)
        fold_kernel = WvdMPairingKernel(alpha_wvdm=alpha_fold)

        f_exp, f_base, f_lofo = [], [], []
        mat_rows: List[Dict[str, float | str]] = []

        for m in test_mats:
            base_tc = base_mc_tcs[m.name]

            cb_lofo = fold_kernel.evaluate(m)
            res_lofo = sim.simulate(
                m, cb_lofo, grid_size=grid_size, n_equil=sweeps, n_meas=sweeps, seed=42
            )

            exp_tc = float(m.exp_tc_k or 0.0)
            f_exp.append(exp_tc)
            f_base.append(base_tc)
            f_lofo.append(float(res_lofo.predicted_tc_k))

            pooled_exp.append(exp_tc)
            pooled_base_pred.append(base_tc)
            pooled_lofo_pred.append(float(res_lofo.predicted_tc_k))

            mat_rows.append(
                {
                    "name": m.name,
                    "formula": m.formula or m.name,
                    "exp_tc_k": exp_tc,
                    "baseline_tc_k": round(base_tc, 1),
                    "lofo_tc_k": round(float(res_lofo.predicted_tc_k), 1),
                }
            )

        exps_np = np.asarray(f_exp)
        base_np = np.asarray(f_base)
        lofo_np = np.asarray(f_lofo)
        neg_mask = exps_np <= 0.01
        pos_mask = ~neg_mask
        n_neg = int(np.sum(neg_mask))
        n_pos = int(np.sum(pos_mask))
        fpr_pct = (100.0 * float(np.sum(lofo_np[neg_mask] > 1.0)) / n_neg) if n_neg > 0 else 0.0
        base_sc_mae = float(np.mean(np.abs(base_np[pos_mask] - exps_np[pos_mask]))) if n_pos > 0 else 0.0
        lofo_sc_mae = float(np.mean(np.abs(lofo_np[pos_mask] - exps_np[pos_mask]))) if n_pos > 0 else 0.0

        fold_results.append(
            LOFOFoldResult(
                family=fam,
                n_train=len(train_mats),
                n_test=len(test_mats),
                n_test_neg=n_neg,
                calibrated_alpha=alpha_fold,
                baseline_mae_k=round(float(np.mean(np.abs(base_np - exps_np))), 2),
                lofo_mae_k=round(float(np.mean(np.abs(lofo_np - exps_np))), 2),
                baseline_sc_only_mae_k=round(base_sc_mae, 2),
                lofo_sc_only_mae_k=round(lofo_sc_mae, 2),
                baseline_rmse_k=round(float(np.sqrt(np.mean((base_np - exps_np) ** 2))), 2),
                lofo_rmse_k=round(float(np.sqrt(np.mean((lofo_np - exps_np) ** 2))), 2),
                lofo_fpr_pct=round(fpr_pct, 2),
                material_predictions=mat_rows,
            )
        )

    alphas = np.array([f.calibrated_alpha for f in fold_results], dtype=np.float64)
    return {
        "baseline_alpha": ALPHA_WVDM_CALIBRATED,
        "joint_all21_alpha": alpha_joint_all,
        "lofo_alpha_mean": round(float(np.mean(alphas)), 6),
        "lofo_alpha_std": round(float(np.std(alphas, ddof=1)), 6),
        "lofo_alpha_cv_pct": round(100.0 * float(np.std(alphas, ddof=1) / np.mean(alphas)), 2),
        "pooled_baseline_metrics": compute_validation_metrics(pooled_base_pred, pooled_exp),
        "pooled_lofo_metrics": compute_validation_metrics(pooled_lofo_pred, pooled_exp),
        "folds": fold_results,
    }


def run_sensitivity_identifiability_audit(
    device: Optional[str] = None,
    grid_size: Tuple[int, int, int] = (14, 14, 10),
    sweeps: int = 110,
) -> Dict[str, object]:
    """Audit parameter elasticities and prove 4-parameter power-law collinearity vs. 1-parameter LOFO.

    Evaluates:
    1. Normalized log-sensitivity `d ln(Tc + T0) / d ln(theta)` across superconducting systems.
    2. Fisher Information `(J^T J)` condition number and pairwise cosine collinearity of the
       proposed 4-parameter expansion `alpha_eff = alpha_0 * (E_F)^a * (m*)^b * (eps)^c`.
    3. Direct 6-Fold LOFO out-of-family MAE comparison: 1-parameter vs. 4-parameter power law.
    """
    sim = WvdMPhaseLockingSimulator(device=device)
    all_mats = get_all_measured_systems()
    sc_mats = [m for m in all_mats if (m.exp_tc_k or 0.0) > 0.05]
    anchors, _ = _build_control_variate_anchors(all_mats, sim, grid_size=grid_size, sweeps=sweeps)
    t0_k = 10.0

    def eval_perturbed_tc(m: CrystalMicrocavityParams, alpha_mult=1.0, ef_mult=1.0, mass_mult=1.0, eps_mult=1.0, theta_mult=1.0) -> float:
        m_p = replace(
            m,
            fermi_energy_ev=m.fermi_energy_ev * ef_mult,
            eff_mass_ratio=m.eff_mass_ratio * mass_mult,
            eps_inplane=max(1.0, m.eps_inplane * eps_mult),
            eps_z_intra=max(1.0, m.eps_z_intra * eps_mult),
            lattice_stiffness_theta_k=m.lattice_stiffness_theta_k * theta_mult,
        )
        cb_p = WvdMPairingKernel(alpha_wvdm=ALPHA_WVDM_CALIBRATED * alpha_mult).evaluate(m_p)
        return anchors.get(m.name, 1.0) * analytical_xy_tc_surrogate_k(m_p, cb_p)

    eps_step = 0.03
    param_specs: List[Tuple[str, Callable[[CrystalMicrocavityParams, float], float]]] = [
        ("alpha_WvdM (Global Coupling)", lambda m, s: eval_perturbed_tc(m, alpha_mult=s)),
        ("E_F (Fermi Energy / Envelope + Retardation)", lambda m, s: eval_perturbed_tc(m, ef_mult=s)),
        ("m*/m_e (Effective Mass / Envelope + Mott)", lambda m, s: eval_perturbed_tc(m, mass_mult=s)),
        ("eps_inf (Optical Cavity Dielectric)", lambda m, s: eval_perturbed_tc(m, eps_mult=s)),
        ("Theta_bond (Debye-Waller Stiffness)", lambda m, s: eval_perturbed_tc(m, theta_mult=s)),
    ]

    sensitivities: List[Dict[str, float | str]] = []
    for label, fn in param_specs:
        elasts = []
        for m in sc_mats:
            tc_hi = fn(m, 1.0 + eps_step)
            tc_lo = fn(m, 1.0 - eps_step)
            d_ln_tc = (math.log(tc_hi + t0_k) - math.log(tc_lo + t0_k)) / (2.0 * eps_step)
            elasts.append(d_ln_tc)
        arr = np.asarray(elasts)
        sensitivities.append(
            {
                "parameter": label,
                "mean_elasticity": round(float(np.mean(arr)), 3),
                "mean_abs_elasticity": round(float(np.mean(np.abs(arr))), 3),
                "max_abs_elasticity": round(float(np.max(np.abs(arr))), 3),
            }
        )

    # Jacobian of 4-parameter power-law alpha_eff = alpha_0 * (E_F/1.0)^a * (m*/1.0)^b * (eps/10.0)^c
    # Notice: d ln(Tc+T0) / d(a) = [d ln(Tc+T0) / d ln(alpha)] * ln(E_F/1.0), etc.
    j_rows = []
    for m in sc_mats:
        tc_hi = eval_perturbed_tc(m, alpha_mult=1.0 + eps_step)
        tc_lo = eval_perturbed_tc(m, alpha_mult=1.0 - eps_step)
        s_alpha = (math.log(tc_hi + t0_k) - math.log(tc_lo + t0_k)) / (2.0 * eps_step)
        ln_ef = math.log(max(m.fermi_energy_ev, 0.05) / 1.0)
        ln_m = math.log(max(m.eff_mass_ratio, 0.05) / 1.0)
        ln_eps = math.log(max(m.eps_inplane, 1.0) / 10.0)
        j_rows.append([s_alpha, s_alpha * ln_ef, s_alpha * ln_m, s_alpha * ln_eps])

    J = np.asarray(j_rows, dtype=np.float64)
    fim = J.T @ J
    cond_fim = float(np.linalg.cond(fim))

    col_norms = np.linalg.norm(J, axis=0)
    cos_mat = (J.T @ J) / np.maximum(np.outer(col_norms, col_norms), 1e-12)
    off_diag_max = float(np.max(np.abs(cos_mat - np.eye(4))))

    # Out-of-family LOFO comparison: 1-param vs unregularized 4-param power law
    lofo_1p_errs, lofo_4p_errs = [], []
    for fam in FAMILY_ORDER:
        tr = [m for m in all_mats if assign_physical_family(m) != fam]
        te = [m for m in all_mats if assign_physical_family(m) == fam]
        if not te:
            continue
        a_1p = calibrate_single_alpha(tr, anchors)

        def loss_4p(theta: np.ndarray) -> float:
            ln_a0, a_exp, b_exp, c_exp = theta
            pos_l, fp_l = [], 0.0
            for m in tr:
                a_eff = math.exp(ln_a0) * ((max(m.fermi_energy_ev, 0.05)) ** a_exp) * (
                    (max(m.eff_mass_ratio, 0.05)) ** b_exp
                ) * ((max(m.eps_inplane, 1.0) / 10.0) ** c_exp)
                a_eff = min(max(a_eff, 1e-4), 0.25)
                cb = WvdMPairingKernel(alpha_wvdm=a_eff).evaluate(m)
                pred = anchors.get(m.name, 1.0) * analytical_xy_tc_surrogate_k(m, cb)
                exp_v = float(m.exp_tc_k or 0.0)
                if exp_v > 0.05:
                    pos_l.append(math.log((pred + t0_k) / (exp_v + t0_k)) ** 2)
                else:
                    fp_l += 5.0 * (pred ** 2)
            return (float(np.mean(pos_l)) if pos_l else 0.0) + fp_l

        opt = minimize(
            loss_4p,
            x0=np.array([math.log(a_1p), 0.0, 0.0, 0.0]),
            method="Nelder-Mead",
            options={"maxiter": 500},
        )
        ln_a0, a_exp, b_exp, c_exp = opt.x

        for m in te:
            exp_v = float(m.exp_tc_k or 0.0)
            cb1 = WvdMPairingKernel(alpha_wvdm=a_1p).evaluate(m)
            p1 = anchors.get(m.name, 1.0) * analytical_xy_tc_surrogate_k(m, cb1)
            lofo_1p_errs.append(abs(p1 - exp_v))

            a_eff = math.exp(ln_a0) * ((max(m.fermi_energy_ev, 0.05)) ** a_exp) * (
                (max(m.eff_mass_ratio, 0.05)) ** b_exp
            ) * ((max(m.eps_inplane, 1.0) / 10.0) ** c_exp)
            a_eff = min(max(a_eff, 1e-4), 0.25)
            cb4 = WvdMPairingKernel(alpha_wvdm=a_eff).evaluate(m)
            p4 = anchors.get(m.name, 1.0) * analytical_xy_tc_surrogate_k(m, cb4)
            lofo_4p_errs.append(abs(p4 - exp_v))

    return {
        "sensitivities": sensitivities,
        "power_law_4param_fim_condition_number": round(cond_fim, 1),
        "power_law_4param_max_cosine_collinearity": round(off_diag_max, 4),
        "lofo_1param_mae_k": round(float(np.mean(lofo_1p_errs)), 2),
        "lofo_4param_powerlaw_mae_k": round(float(np.mean(lofo_4p_errs)), 2),
    }


def quantify_material_uncertainty(
    mat: CrystalMicrocavityParams,
    n_samples: int = 250,
    mode_override: Optional[str] = None,
    alpha_rel_sigma: float = 0.035,
    device: Optional[str] = None,
    seed: int = 2026,
) -> UncertaintySummary:
    """Propagate input parameter + calibration uncertainty for Mode A or Mode B prediction.

    - **Mode A (`Literature/DFT-Curated`)**: `±6%` on `(m*, E_F)`, `±8%` on `eps`, `±0.4 deg` on `phi`.
    - **Mode B (`Structure-Only Heuristic Prior`)**: `±18%` log-normal uncertainty on unmeasured
      `(m*, E_F)` priors, `±20%` on `eps_inf`, `±25%` on `eps_0`, `±12%` on `Theta_bond`,
      `±0.6 deg` on bridge angles, and `±0.05` on carrier occupancy, stacked with `alpha_WvdM`
      LOFO calibration uncertainty (`±3.5%`).
    """
    sim = WvdMPhaseLockingSimulator(device=device)
    base_kernel = WvdMPairingKernel(alpha_wvdm=ALPHA_WVDM_CALIBRATED)
    cb0 = base_kernel.evaluate(mat)
    res0 = sim.simulate(mat, cb0, grid_size=(16, 16, 12), n_equil=140, n_meas=140, seed=42)
    nominal_tc = float(res0.predicted_tc_k)

    sur0 = analytical_xy_tc_surrogate_k(mat, cb0)
    anchor = (nominal_tc / sur0) if (sur0 > 0.2 and nominal_tc > 0.0) else 1.0

    is_mode_b = (
        mode_override == "B"
        or "Heuristic" in mat.input_mode
        or "Prior" in mat.input_mode
        or "Structure-Only" in mat.input_mode
    ) and (mode_override != "A")

    if is_mode_b:
        mode_label = "Mode B (Structure-Only Prior ±18-20%)"
        sig_m, sig_ef, sig_eps, sig_eps0, sig_th, sig_ang, sig_occ = 0.18, 0.18, 0.20, 0.25, 0.12, 0.60, 0.05
    else:
        mode_label = "Mode A (Literature/DFT ±6-8%)"
        sig_m, sig_ef, sig_eps, sig_eps0, sig_th, sig_ang, sig_occ = 0.06, 0.06, 0.08, 0.10, 0.06, 0.35, 0.02

    rng = np.random.default_rng(seed)
    z_alpha = rng.normal(0.0, alpha_rel_sigma, size=n_samples)
    z_mass = rng.normal(0.0, sig_m, size=n_samples)
    z_ef = rng.normal(0.0, sig_ef, size=n_samples)
    z_eps = rng.normal(0.0, sig_eps, size=n_samples)
    z_eps0 = rng.normal(0.0, sig_eps0, size=n_samples)
    z_th = rng.normal(0.0, sig_th, size=n_samples)
    d_ang = rng.normal(0.0, sig_ang, size=n_samples)
    d_occ = rng.normal(0.0, sig_occ, size=n_samples)

    tcs = np.empty(n_samples, dtype=np.float64)
    for i in range(n_samples):
        ang_xy = min(180.0, max(90.0, mat.bond_angle_inplane_deg + float(d_ang[i])))
        ang_z = min(180.0, max(90.0, mat.bond_angle_z_deg + float(d_ang[i])))
        occ_i = (
            mat.carrier_occupancy
            if mat.carrier_occupancy < 0.10
            else min(1.0, max(0.12, mat.carrier_occupancy + float(d_occ[i])))
        )
        m_i = replace(
            mat,
            eff_mass_ratio=max(0.05, mat.eff_mass_ratio * math.exp(float(z_mass[i]))),
            fermi_energy_ev=max(0.03, mat.fermi_energy_ev * math.exp(float(z_ef[i]))),
            eps_inplane=max(1.0, mat.eps_inplane * math.exp(float(z_eps[i]))),
            eps_z_intra=max(1.0, mat.eps_z_intra * math.exp(float(z_eps[i]))),
            static_eps0=max(1.0, mat.static_eps0 * math.exp(float(z_eps0[i]))),
            lattice_stiffness_theta_k=max(60.0, mat.lattice_stiffness_theta_k * math.exp(float(z_th[i]))),
            bond_angle_inplane_deg=ang_xy,
            bond_angle_z_deg=ang_z,
            carrier_occupancy=occ_i,
        )
        a_i = ALPHA_WVDM_CALIBRATED * math.exp(float(z_alpha[i]))
        cb_i = WvdMPairingKernel(alpha_wvdm=a_i).evaluate(m_i)
        tcs[i] = anchor * analytical_xy_tc_surrogate_k(m_i, cb_i)

    # Identify dominant input uncertainty driver via squared rank/linear correlation
    drivers = {
        "m*/m_e (Effective Mass Prior)": z_mass,
        "E_F (Fermi Energy Prior)": z_ef,
        "eps_inf (Optical Dielectric Tensor)": z_eps,
        "phi_bond (Bridge Bond Angle)": d_ang,
        "alpha_WvdM (Calibration Scale)": z_alpha,
    }
    if float(np.std(tcs)) < 1e-3:
        dom_name = "None (Sub-Threshold Nonsuperconducting)"
        dom_share = 0.0
    else:
        r2_scores = {}
        for d_label, vec in drivers.items():
            c = np.corrcoef(vec, tcs)[0, 1]
            r2_scores[d_label] = float(c * c) if np.isfinite(c) else 0.0
        tot_r2 = max(sum(r2_scores.values()), 1e-9)
        dom_name = max(r2_scores, key=r2_scores.get)
        dom_share = 100.0 * r2_scores[dom_name] / tot_r2

    return UncertaintySummary(
        material_name=mat.name,
        formula=mat.formula or mat.name,
        input_mode=mode_label,
        n_samples=n_samples,
        nominal_tc_k=round(nominal_tc, 1),
        median_tc_k=round(float(np.percentile(tcs, 50.0)), 1),
        mean_tc_k=round(float(np.mean(tcs)), 1),
        std_tc_k=round(float(np.std(tcs, ddof=1)), 1),
        ci95_low_k=round(float(np.percentile(tcs, 2.5)), 1),
        ci95_high_k=round(float(np.percentile(tcs, 97.5)), 1),
        iqr25_k=round(float(np.percentile(tcs, 25.0)), 1),
        iqr75_k=round(float(np.percentile(tcs, 75.0)), 1),
        prob_superconducting_pct=round(100.0 * float(np.mean(tcs > 1.0)), 1),
        prob_above_ln2_77k_pct=round(100.0 * float(np.mean(tcs > 77.0)), 1),
        dominant_driver=dom_name,
        driver_variance_share_pct=round(dom_share, 1),
    )


def run_holdout_antileakage_and_hyperparam_audit(
    n_jitter_trials: int = 100,
    jitter_sigma: float = 0.15,
    device: Optional[str] = None,
    grid_size: Tuple[int, int, int] = (16, 16, 12),
    sweeps: int = 140,
    seed: int = 2026,
) -> Dict[str, object]:
    """Run three anti-leakage & constitutive-hyperparameter robustness audits:

    1. **8-Holdout ±15% Simultaneous Input-Jitter Test**: Injects independent log-normal noise
       (`sigma = 0.15`) into `(m*, E_F, eps_xy, eps_z, eps_0, chi_m, n_occ)` across `n_jitter_trials`
       with locked `alpha_WvdM = 0.00755` to test whether Holdout accuracy relies on fine-tuned inputs.
    2. **8-Holdout Zero-Literature-Electronic-Parameter Ablation**: Replaces all compound-specific
       literature `(m*, E_F, eps_xy, eps_z, eps_0, chi_m, Theta_bond)` on the 8 Holdout systems with
       generic `SPECIES_ELECTRONIC_PRIORS` and family-level dielectric defaults (`14-16`), testing
       pure crystal-geometry + doping/FM ranking power.
    3. **Fixed Constitutive Hyperparameter Perturbation Matrix**: Swings fixed kernel exponents/scales
       (`gamma_eps = 0.60 ± 17%`, `kappa_bend = 28 ± 29%`, `U_Mott = 0.0138 ± 30%`, `E_sat = 1.8 ± 28%`)
       across all 21 measured systems without recalibrating `alpha_WvdM`.
    """
    from pymatgen.core import Composition

    sim = WvdMPhaseLockingSimulator(device=device)
    kernel = WvdMPairingKernel(alpha_wvdm=ALPHA_WVDM_CALIBRATED)
    all_21 = get_all_measured_systems()
    hold_8 = get_holdout_validation_set()
    anchors, base_mc = _build_control_variate_anchors(all_21, sim, grid_size=grid_size, sweeps=sweeps)

    # 1. ±15% Random Input Jitter across Holdout-8
    rng = np.random.default_rng(seed)
    jitter_mat = np.zeros((n_jitter_trials, len(hold_8)), dtype=np.float64)
    for t in range(n_jitter_trials):
        for j, m in enumerate(hold_8):
            occ_j = (
                m.carrier_occupancy
                if m.carrier_occupancy < 0.10
                else min(1.0, max(0.15, m.carrier_occupancy * math.exp(float(rng.normal(0.0, 0.10)))))
            )
            mp = replace(
                m,
                eff_mass_ratio=max(0.05, m.eff_mass_ratio * math.exp(float(rng.normal(0.0, jitter_sigma)))),
                fermi_energy_ev=max(0.03, m.fermi_energy_ev * math.exp(float(rng.normal(0.0, jitter_sigma)))),
                eps_inplane=max(1.0, m.eps_inplane * math.exp(float(rng.normal(0.0, jitter_sigma)))),
                eps_z_intra=max(1.0, m.eps_z_intra * math.exp(float(rng.normal(0.0, jitter_sigma)))),
                static_eps0=max(1.0, m.static_eps0 * math.exp(float(rng.normal(0.0, jitter_sigma)))),
                mag_suscept=max(0.0, m.mag_suscept * math.exp(float(rng.normal(0.0, jitter_sigma)))),
                carrier_occupancy=occ_j,
            )
            cb = kernel.evaluate(mp)
            jitter_mat[t, j] = anchors[m.name] * analytical_xy_tc_surrogate_k(mp, cb)

    hold_exps = [float(m.exp_tc_k or 0.0) for m in hold_8]
    rhos, fprs, sc_maes = [], [], []
    for t in range(n_jitter_trials):
        mt = compute_validation_metrics(list(jitter_mat[t]), hold_exps)
        rhos.append(mt["spearman_rho"])
        fprs.append(mt["false_positive_rate_pct"])
        sc_maes.append(mt["sc_only_mae_k"])

    jitter_rows = []
    for j, m in enumerate(hold_8):
        col = jitter_mat[:, j]
        jitter_rows.append(
            {
                "name": m.name,
                "exp_tc_k": float(m.exp_tc_k or 0.0),
                "mode_a_tc_k": round(base_mc[m.name], 1),
                "jitter_median_tc_k": round(float(np.median(col)), 1),
                "jitter_p5_k": round(float(np.percentile(col, 5.0)), 1),
                "jitter_p95_k": round(float(np.percentile(col, 95.0)), 1),
            }
        )

    # 2. Zero-Literature-Electronic-Parameter Ablation on Holdout-8
    ablation_rows = []
    abl_preds = []
    for m in hold_8:
        clean_formula = (m.formula or "Cu").replace("+d", "").replace("8+delta", "8")
        comp = Composition(clean_formula)
        el_fracs = comp.get_el_amt_dict()
        active_els = [
            (el, amt) for el, amt in el_fracs.items() if el in SPECIES_ELECTRONIC_PRIORS and el not in {"O", "F"}
        ]
        if not active_els:
            active_els = [(el, amt) for el, amt in el_fracs.items() if el in SPECIES_ELECTRONIC_PRIORS]
        w_sum = sum(amt for _, amt in active_els) or 1.0
        m_prior = sum(SPECIES_ELECTRONIC_PRIORS[el][0] * amt for el, amt in active_els) / w_sum
        ef_prior = sum(SPECIES_ELECTRONIC_PRIORS[el][1] * amt for el, amt in active_els) / w_sum
        chi_prior = sum(SPECIES_ELECTRONIC_PRIORS[el][2] * amt for el, amt in active_els) / w_sum

        if "H" in el_fracs and "S" in el_fracs:
            eps_p, eps0_p, th_p = 15.0, 18.0, 1150.0
        elif m.archetype == "Polar-Slab":
            eps_p, eps0_p, th_p = 16.0, 60.0, 380.0
        elif any(k in el_fracs for k in ("Cu", "Ni", "Fe")):
            eps_p, eps0_p, th_p = (6.5 if len(el_fracs) == 1 else 15.0), 22.0, 360.0
        else:
            eps_p, eps0_p, th_p = 14.0, 18.0, 320.0

        m_abl = replace(
            m,
            eff_mass_ratio=round(m_prior, 2),
            fermi_energy_ev=round(ef_prior if m.carrier_occupancy >= 0.10 else 0.06, 2),
            mag_suscept=round(chi_prior, 2),
            eps_inplane=eps_p,
            eps_z_intra=(eps_p if (m.dim_type == "3D" or m.n_planes_per_cell >= 2) else 6.0),
            eps_z_inter=(eps_p if m.dim_type == "3D" else 5.0),
            static_eps0=eps0_p,
            lattice_stiffness_theta_k=th_p,
        )
        cb_abl = kernel.evaluate(m_abl)
        res_abl = sim.simulate(m_abl, cb_abl, grid_size=grid_size, n_equil=sweeps, n_meas=sweeps, seed=42)
        pred_abl = round(float(res_abl.predicted_tc_k), 1)
        abl_preds.append(pred_abl)
        ablation_rows.append(
            {
                "name": m.name,
                "prior_m_eff": m_abl.eff_mass_ratio,
                "prior_ef_ev": m_abl.fermi_energy_ev,
                "prior_eps": eps_p,
                "prior_only_tc_k": pred_abl,
                "mode_a_tc_k": round(base_mc[m.name], 1),
                "exp_tc_k": float(m.exp_tc_k or 0.0),
            }
        )

    ablation_metrics = compute_validation_metrics(abl_preds, hold_exps)

    # 3. Fixed Constitutive Hyperparameter Perturbation Matrix across All 21 Measured Systems
    def eval_hyper(mat: CrystalMicrocavityParams, gamma_eps=0.60, bend_k=28.0, mott_c=0.0138, e_sat=1.80) -> float:
        xi = 6.132 / math.sqrt(max(mat.eff_mass_ratio * mat.fermi_energy_ev, 0.02))

        def twg(ang: float) -> float:
            d = math.pi - math.radians(ang)
            c = math.cos(d)
            return 0.0 if c <= 0.0 else (c ** 4) / (1.0 + bend_k * (math.sin(d) ** 2))

        txy, tz = twg(mat.bond_angle_inplane_deg), twg(mat.bond_angle_z_deg)
        fdw = math.exp(-26.0 / max(mat.lattice_stiffness_theta_k, 80.0))
        soc_c = min(max(mat.soc_lock_factor, 0.0), 1.0)
        apin = 1.0 + 0.30 * soc_c + (0.18 if mat.archetype == "Coaxial-Ring" else 0.0)

        qxy = ((max(mat.eps_inplane, 1.0) / 4.0) ** gamma_eps) * (1.0 + 0.55 * mat.mag_suscept) * txy * fdw * apin
        qzi = ((max(mat.eps_z_intra, 1.0) / 4.0) ** gamma_eps) * (1.0 + 0.60 * mat.mag_suscept) * tz * fdw * apin
        chize = 0.55 * mat.mag_suscept if mat.dim_type == "3D" else 0.15 * mat.mag_suscept
        qze = ((max(mat.eps_z_inter, 1.0) / 4.0) ** gamma_eps) * (1.0 + chize) * tz * fdw * (1.0 + 0.15 * soc_c)

        ebeat = mat.fermi_energy_ev / (1.0 + mat.fermi_energy_ev / e_sat)
        jxy = ALPHA_WVDM_CALIBRATED * ebeat * qxy * math.exp(-mat.d_inplane / xi)
        jzi = ALPHA_WVDM_CALIBRATED * ebeat * qzi * math.exp(-mat.d_z_intra / xi)
        xiz = (
            xi
            if (mat.dim_type == "3D" or mat.archetype == "Coaxial-Ring")
            else max(xi * math.sqrt(min(max(mat.eps_z_inter, 1.0) / max(mat.eps_inplane, 1.0), 1.0)), 0.8)
        )
        jze = ALPHA_WVDM_CALIBRATED * ebeat * qze * math.exp(-mat.d_z_inter / xiz)

        gmag = 2.0 if (mat.dim_type == "1D-Chain" or mat.archetype == "Coaxial-Ring") else 1.0
        mueff = 1.0 + mat.mag_suscept + 0.25 * soc_c
        vmxy = gmag * MU0_MUB2_OVER_4PI_EV_A3 * mueff / ((mat.d_inplane ** 2 + 0.35 ** 2) ** 1.5)
        vmzi = gmag * MU0_MUB2_OVER_4PI_EV_A3 * mueff / ((mat.d_z_intra ** 2 + 0.35 ** 2) ** 1.5)
        vmze = gmag * MU0_MUB2_OVER_4PI_EV_A3 * mueff / ((mat.d_z_inter ** 2 + 0.35 ** 2) ** 1.5)

        def vc(r_a: float, ehf: float) -> float:
            est = max(ehf, math.sqrt(max(ehf, 1.0) * max(mat.static_eps0, ehf)))
            qtf_p = 1.15 * ((max(mat.eff_mass_ratio * mat.fermi_energy_ev, 0.02)) ** 0.35)
            qtf = max(qtf_p, 1.06) if mat.carrier_occupancy >= 0.25 else qtf_p * (mat.carrier_occupancy ** 0.25)
            vtf = (E2_OVER_4PI_EPS0_EV_A / (max(est, 1.0) * math.sqrt(r_a * r_a + 0.35 * 0.35))) * math.exp(-qtf * r_a)
            ret = 1.0 + 2.2 * math.log(1.0 + mat.fermi_energy_ev / 0.15)
            vm = mott_c * (max(mat.eff_mass_ratio - 1.02, 0.0) / (1.0 + 1.2 * mat.fermi_energy_ev)) * math.exp(
                -((r_a / 2.95) ** 2)
            )
            return (vtf / ret) + vm

        cdw_f, _ = WvdMPairingKernel.compute_cdw_and_hull_stability(mat, max(jxy, jzi))
        fs = (mat.fermi_energy_ev / (mat.fermi_energy_ev + 0.18 * mat.eff_mass_ratio)) * min(
            max(mat.carrier_occupancy, 0.01), 1.0
        )
        fmp = (
            max(0.0, 1.0 - (mat.ferromagnetic_moment_mub / 0.65) ** 2)
            if (mat.ferromagnetic_moment_mub >= 0.55 and mat.dim_type != "1D-Chain")
            else 1.0
        )

        pxy = max(jxy + vmxy - vc(mat.d_inplane, mat.eps_inplane), 0.0) * cdw_f * fmp
        pzi = max(jzi + vmzi - vc(mat.d_z_intra, mat.eps_z_intra), 0.0) * cdw_f * fmp
        pze = max(jze + vmze - vc(mat.d_z_inter, mat.eps_z_inter), 0.0) * cdw_f * fmp

        cb0 = kernel.evaluate(mat)
        cb_p = replace(
            cb0,
            k_xy_mev=pxy * fs * 1e3,
            k_z_intra_mev=pzi * fs * 1e3,
            k_z_inter_mev=pze * fs * 1e3,
            passes_prescreen=(mat.ferromagnetic_moment_mub < 0.65 and pxy * fs > 1e-6),
        )
        return anchors.get(mat.name, 1.0) * analytical_xy_tc_surrogate_k(mat, cb_p)

    pert_specs = [
        ("Nominal (gamma=0.60, kappa=28, U=0.0138, Es=1.8)", {}),
        ("Dielectric exponent gamma_eps = 0.50 (-17%)", {"gamma_eps": 0.50}),
        ("Dielectric exponent gamma_eps = 0.70 (+17%)", {"gamma_eps": 0.70}),
        ("Bending-loss factor kappa_bend = 20 (-29%)", {"bend_k": 20.0}),
        ("Bending-loss factor kappa_bend = 36 (+29%)", {"bend_k": 36.0}),
        ("Mott heavy-d penalty U_0 = 0.010 (-28%)", {"mott_c": 0.0100}),
        ("Mott heavy-d penalty U_0 = 0.018 (+30%)", {"mott_c": 0.0180}),
        ("Beat saturation E_sat = 1.3 eV (-28%)", {"e_sat": 1.30}),
        ("Beat saturation E_sat = 2.3 eV (+28%)", {"e_sat": 2.30}),
    ]
    exps_21 = [float(m.exp_tc_k or 0.0) for m in all_21]
    hyper_rows = []
    for label, kw in pert_specs:
        p21 = [eval_hyper(m, **kw) for m in all_21]
        mt = compute_validation_metrics(p21, exps_21)
        hyper_rows.append(
            {
                "perturbation": label,
                "fpr_pct": mt["false_positive_rate_pct"],
                "r2_score": mt["r2_score"],
                "all_mae_k": mt["mae_k"],
                "sc_only_mae_k": mt["sc_only_mae_k"],
            }
        )

    return {
        "jitter_n_trials": n_jitter_trials,
        "jitter_sigma_pct": round(jitter_sigma * 100.0, 1),
        "jitter_median_spearman_rho": round(float(np.median(rhos)), 4),
        "jitter_p5_spearman_rho": round(float(np.percentile(rhos, 5.0)), 4),
        "jitter_max_fpr_pct": round(float(np.max(fprs)), 2),
        "jitter_median_sc_only_mae_k": round(float(np.median(sc_maes)), 2),
        "jitter_rows": jitter_rows,
        "prior_ablation_metrics": ablation_metrics,
        "prior_ablation_rows": ablation_rows,
        "hyperparameter_perturbation_rows": hyper_rows,
    }
