"""Independent physical quantities. No Tc calibration or material defaults."""
import math

import numpy as np
from scipy import constants as c
from scipy.integrate import quad


def _check(**values):
    for name, x in values.items():
        if isinstance(x, bool) or not isinstance(x, (int, float)) or not math.isfinite(x) or x < 0:
            raise ValueError(f"{name} must be finite and nonnegative")


def _positive(**values):
    _check(**values)
    if not all(values.values()):
        raise ValueError(f"Expected positive {', '.join(values)}")


def orbit_geometry(frequency_t):
    """Onsager extremal area and equal-area circular radius, without a dispersion."""
    _positive(frequency_t=frequency_t)
    area = 2 * math.pi * c.e * frequency_t / c.hbar * c.angstrom**2
    k = math.sqrt(area / math.pi)
    return dict(area_inv_angstrom2=area, equivalent_radius_inv_angstrom=k,
                half_wavelength_angstrom=math.pi / k, inverse_two_kf_angstrom=1 / (2 * k))


def parabolic_scales(mass_ratio, fermi_ev):
    """Isotropic parabolic band measured from its edge. Neither length fixes a core cutoff."""
    _positive(mass_ratio=mass_ratio, fermi_ev=fermi_ev)
    kf = math.sqrt(2 * mass_ratio * c.m_e * fermi_ev * c.e) * c.angstrom / c.hbar
    return dict(kf_inv_angstrom=kf, half_wavelength_angstrom=math.pi / kf,
                inverse_two_kf_angstrom=1 / (2 * kf))


def london(mass_ratio, density_3d_m3):
    """Local London response along one principal axis using electron conventions."""
    _positive(mass_ratio=mass_ratio)
    _check(density_3d_m3=density_3d_m3)
    inverse_square = c.mu_0 * c.e**2 * density_3d_m3 / (mass_ratio * c.m_e)
    return dict(inverse_square_m2=inverse_square,
                penetration_depth_m=1 / math.sqrt(inverse_square) if inverse_square else None)


def retardation(screened_ev, dos_per_spin_per_ev, electronic_ev, phonon_ev):
    """Leading-log, single-channel Morel–Anderson with matching per-site normalization."""
    _check(screened_ev=screened_ev)
    _positive(dos=dos_per_spin_per_ev, electronic_ev=electronic_ev, phonon_ev=phonon_ev)
    if electronic_ev <= phonon_ev:
        raise ValueError("Electronic cutoff must exceed the phonon scale. Check scale separation.")
    mu = screened_ev * dos_per_spin_per_ev
    mu_star = mu / (1 + mu * math.log(electronic_ev / phonon_ev))
    return dict(mu=mu, mu_star=mu_star, effective_ev=mu_star / dos_per_spin_per_ev)


def debye_waller(mass_u, theta_d_k, temperature_k, q_inv_angstrom):
    """Isotropic harmonic Debye displacement along q, including zero-point motion."""
    _positive(mass_u=mass_u, theta_d_k=theta_d_k)
    _check(temperature_k=temperature_k, q=q_inv_angstrom)
    t = temperature_k / theta_d_k
    # Integral of x/(exp(x)-1). Beyond floating-point resolution use its infinite limit.
    if t == 0:
        thermal = 0.0
    elif 1 / t > -math.log(np.finfo(float).eps) * 2:
        thermal = t**2 * math.pi**2 / 6
    else:
        integral = quad(lambda x: x / math.expm1(x) if x else 1, 0, 1 / t)[0]
        thermal = t**2 * integral
    u2 = 3 * c.hbar**2 * (1 / 4 + thermal) / (mass_u * c.atomic_mass * c.k * theta_d_k)
    exponent = (q_inv_angstrom / c.angstrom)**2 * u2
    return dict(projected_msd_angstrom2=u2 / c.angstrom**2,
                amplitude=math.exp(-exponent / 2), intensity=math.exp(-exponent))


def sheet_stiffness(mass_ratio, density_2d_m2=None, density_3d_m3=None, thickness_m=None):
    """Electron number density and electron effective mass. Convert thickness exactly once."""
    _positive(mass_ratio=mass_ratio)
    if density_2d_m2 is None:
        _check(density_3d_m3=density_3d_m3)
        _positive(thickness_m=thickness_m)
        density_2d_m2 = density_3d_m3 * thickness_m
    elif density_3d_m3 is not None or thickness_m is not None:
        raise ValueError("Supply sheet density alone or volume density and thickness")
    _check(density_2d_m2=density_2d_m2)
    return dict(sheet_ev=c.hbar**2 * density_2d_m2 / (4 * mass_ratio * c.m_e * c.e))


def crossings(temperatures, difference):
    """Return every isolated zero or sign change. Multiple crossings require inspection."""
    roots = []
    for i, y in enumerate(difference):
        if y == 0:
            roots.append(float(temperatures[i]))
        elif i and y * difference[i - 1] < 0:
            x0, x1 = temperatures[i - 1:i + 1]
            roots.append(float(x0 + (x1 - x0) * difference[i - 1] / (difference[i - 1] - y)))
    return roots


def uniform_xy(sheet_ev, interlayer_ev, sizes, temperatures_k, equil, measurements, seed):
    """Conditional 3D phase ordering for uniform square layers with bare XY bond energies."""
    from .simulator import WvdMPhaseLockingSimulator

    # A bare sheet weight maps to a square-lattice bond by matching the
    # continuum gradient energy. A measured renormalized stiffness would
    # double count fluctuations and must stay outside this calculation.
    if isinstance(sheet_ev, dict):
        sheet_ev = sheet_stiffness(**sheet_ev)["sheet_ev"]
    _positive(sheet_ev=sheet_ev, interlayer_ev=interlayer_ev)
    if len(sizes) < 2 or any(type(n) is not int or n < 4 or n % 2 for n in sizes) or sizes != sorted(set(sizes)):
        raise ValueError("Provide increasing distinct even cubic sizes >= 4")
    if any(type(n) is not int or n < 0 for n in (seed, equil, measurements)) or measurements < 4:
        raise ValueError("Invalid seed or sweep counts")
    t = np.asarray(temperatures_k, dtype=float)
    if t.ndim != 1 or len(t) < 2 or not np.isfinite(t).all() or t[0] <= 0 or not np.all(np.diff(t) > 0):
        raise ValueError("Provide increasing positive temperatures in K")
    # Only use the sampler. One identical plane per cell gives unit weights throughout.
    # No legacy pre-screen, penetration-depth multiplier or fitted crossing criterion.
    sim = WvdMPhaseLockingSimulator(device="cpu")
    curves = {}
    roots = {}
    previous = None
    for n in sizes:
        _, ups, _, _ = sim._run_numpy(sheet_ev, interlayer_ev, interlayer_ev, 1,
                                     (n, n, n), t, equil, measurements, seed + n)
        scaled = n * ups / (c.k * t / c.e)
        curves[str(n)] = scaled.tolist()
        if previous is not None:
            roots[f"{previous},{n}"] = crossings(t, scaled - curves[str(previous)])
        previous = n
    return dict(bare_sheet_ev=sheet_ev, scaled_helicity=curves, candidate_crossings_k=roots,
                interpretation="Conditional finite-size crossings. Check seeds, sizes and equilibration. "
                               "An empty list means unresolved. No material Tc is inferred.")


def evaluate_physics(payload):
    """Require explicit provenance and reject unknown inputs, including target labels."""
    if not isinstance(payload, dict) or set(payload) != {"source", "conditions", "calculations"}:
        raise ValueError("Expected source, conditions and calculations")
    for field in ("source", "conditions"):
        if not isinstance(payload[field], str) or not payload[field].strip():
            raise ValueError(f"Missing {field}")
    funcs = dict(orbit_geometry=orbit_geometry, parabolic_scales=parabolic_scales, london=london,
                 retardation=retardation, debye_waller=debye_waller,
                 sheet_stiffness=sheet_stiffness, uniform_xy=uniform_xy)
    jobs = payload["calculations"]
    if not isinstance(jobs, dict) or not jobs or not jobs.keys() <= funcs.keys():
        raise ValueError(f"Request one or more of {list(funcs)}")
    results = {}
    for name, args in jobs.items():
        try:
            results[name] = funcs[name](**args)
        except (ValueError, TypeError, OverflowError) as exc:
            raise ValueError(f"{name} unavailable: {exc}") from exc
    return dict(inputs=payload, results=results, material_tc_k=None)
