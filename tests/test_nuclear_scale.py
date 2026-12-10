import pytest
from scripts.check_nuclear_scale import cu_bound, orbital_spin


def test_direct_nuclear_size_is_small_in_selected_basis():
    result = cu_bound()
    assert 0 < result["form_factor_deviation_bound"] < 3e-9
    assert 0 < result["separation_change_bound_ev"] < result["separation_ev"]/1000


def test_double_circle_and_trefoil_inequality():
    assert orbital_spin(0) == pytest.approx(.5)
    for x in (.01, .25, .5, .99):
        upper = 2*(1+x*x/2)/(4+9*x*x)
        assert 0 < orbital_spin(x) <= upper < .5
    with pytest.raises(ValueError):
        orbital_spin(1)
