"""DP01–09. Conditional static induction and neutral internal exchange."""
import math

from scipy import constants as c

from .pairing_checks import COULOMB, OMEGA, REST
from .physics import _check, _positive


def static_pair(u):
    """DP01–03. u is volume polarizability divided by separation cubed."""
    _check(u=u)
    if u >= .5:
        raise ValueError("The full dipole Hessian must be strictly positive")
    return dict(induction_fraction=u/(1+2*u),
                net_energy_fraction=(1+u)/(1+2*u),
                outward_force_fraction=(1+2*u*u)/(1+2*u)**2,
                scaled_min_curvature=1-2*u)


def internal_levels(e1, e2, g):
    """DP05–06. Positive gaps and real coupling in one common energy unit."""
    _positive(e1=e1, e2=e2)
    if isinstance(g, bool) or not math.isfinite(g):
        raise ValueError("Expected finite real coupling")
    total = e1+e2
    even = math.hypot(total, 2*g)
    return dict(ground_lowering=2*g*(g/(total+even)), even_splitting=even,
                odd_splitting=math.hypot(e1-e2, 2*g))


def net_weights(e1_ev, e2_ev, temperature_k):
    """DP07. Bare commutator weights of X1 X2 at g=0."""
    _positive(e1_ev=e1_ev, e2_ev=e2_ev)
    _check(temperature_k=temperature_k)
    if temperature_k == 0:
        return dict(difference=0., sum_line=1.)
    lo, hi = sorted((e1_ev, e2_ev))
    thermal = temperature_k*(c.k/c.e)
    z = math.exp(-lo/thermal)
    partition = (1+z)*(1+math.exp(-hi/thermal))
    return dict(difference=z*(-math.expm1(-(hi-lo)/thermal))/partition,
                sum_line=-math.expm1(-(lo+hi)/thermal)/partition)


def threshold_ev(repulsion_ev, gap_sum_ev):
    """DP08. Strictly exceed this magnitude to overcome a local cost."""
    _positive(repulsion_ev=repulsion_ev, gap_sum_ev=gap_sum_ev)
    return math.sqrt(repulsion_ev*(gap_sum_ev+repulsion_ev))


def report(distance_a, temperature_k):
    """DP04, DP07–08. Hypothetical rest-gap floor and one oscillator budget."""
    _positive(distance_a=distance_a, temperature_k=temperature_k)
    r = distance_a*c.angstrom
    volume = COULOMB/(c.m_e*OMEGA**2)
    u = volume/r**3
    response = static_pair(u)
    bare = COULOMB/r/c.e
    floor = bare*response["net_energy_fraction"]
    return dict(
        scope="Two fixed charges in vacuum. Conditional bounds only. "
              "Internal gaps >= rest energy and residual oscillator weight <= e^2/m_e.",
        distance_a=distance_a, temperature_k=temperature_k, assumed_min_gap_ev=REST/c.e,
        static=dict(bare_repulsion_ev=bare, max_volume_m3=volume, max_u=u,
                    max_induction_lowering_ev=bare*response["induction_fraction"],
                    min_net_repulsion_ev=floor,
                    negative_energy_bound_state=False),
        neutral_exchange=dict(
            bare_difference_log10_weight_upper=-REST/(c.k*temperature_k*math.log(10)),
            local_cost_requires_abs_g_above_ev=threshold_ev(floor, 2*REST/c.e),
            microscopic_g_ev=None, transfers_charge=False),
        material_pair_binding_ev=None, material_tc_k=None)
