"""JW01–07. Check the screened kernel against direct energy-frequency algebra."""
import numpy as np
import pytest
from scipy.sparse import csr_matrix

from wvdm_sc.cli import main
from wvdm_sc.screened import (band_grid, cell_weights, crossing, evaluate, leading,
                              normal, reduced_response, tail_density)


def test_schur_against_full_anomalous_hessian():
    g = np.array([[.02, .04, .03], [.15, .2, .1], [.3, .1, .06]])
    tail = np.array([.12, .19, .6])
    hats = np.array([[1., 0.], [.35, .65], [0., 1.]])
    w = np.array([[6., 1.], [1., 2.]])
    p = np.array([[4., .5, 1.], [.5, 3., .2], [1., .2, 2.]])
    u = reduced_response(g, tail, csr_matrix(hats), w)
    # Collapse the static high tail to one extra column per energy.
    root = np.sqrt(np.column_stack((g, tail))).ravel()
    x = root[:, None]*np.tile(np.eye(4)[:, :3], (3, 1))
    z = root[:, None]*np.repeat(hats, 4, axis=0)
    ref = np.eye(len(root))+z @ w @ z.T
    np.testing.assert_allclose(u, x.T @ np.linalg.solve(ref, x), atol=1e-14)
    critical = leading(p, u)
    for factor in (.9, 1., 1.1):
        v = np.linalg.eigvalsh(ref-factor*x @ p @ x.T/critical)[0]
        if factor == 1:
            assert abs(v) < 1e-13
        else:
            assert (1-factor)*v > 0
    with pytest.raises(ArithmeticError, match="positive definite"):
        reduced_response(g, tail, csr_matrix(hats), -10*w)


def test_digamma_tail_and_cell_integral():
    t = .67
    x = np.array([-12., -.002, 0., .002, 12.])
    # Moving one positive frequency from tail to active must conserve weight.
    n = 5
    first = 2*t/(((2*n+1)*np.pi*t)**2+x*x)
    np.testing.assert_allclose(tail_density(x, t, n)-tail_density(x, t, n+1), first,
                               rtol=1e-12)
    band = band_grid([-100, 0, 100], [.1, .1, .1], [-100, 100], np.zeros((2, 2)), 3)
    a = np.array([.002, 1., 400.])
    np.testing.assert_allclose(cell_weights(band, a, t).sum(axis=0),
                               .4*t*np.arctan(100/a)/a)
    minus = np.eye(3)
    lifted, residual = normal(band, minus, t, 1e-12)
    np.testing.assert_allclose(lifted, np.pi*t*np.arange(1, 6, 2) +
                               lifted*cell_weights(band, lifted, t).sum(axis=0)/(.2))
    assert residual < 1e-12
    with pytest.raises(ArithmeticError):
        normal(band, minus, t, 1e-14, steps=1)


def test_zero_screening_and_positive_repulsion():
    def make(w):
        return band_grid([-1000, 0, 1000], [.01]*3, [-1000, 0, 1000],
                         np.full((3, 3), w), 2)

    data = ([20.], [.8], 32)
    zero = crossing(make(0.), *data)
    bare = crossing(make(10.), *data, screened=False)
    rep = crossing(make(10.), *data)
    assert zero["lower_k"] == bare["lower_k"] > rep["upper_k"]
    assert evaluate(make(10.), *data[:2], rep["lower_k"], 32)["eigenvalue"] >= 1
    assert evaluate(make(10.), *data[:2], rep["upper_k"], 32)["eigenvalue"] < 1
    with pytest.raises(ValueError):
        band_grid([0, 100], [.1, .1], [-1, 1], np.eye(2), 2)


def test_source_gate(tmp_path, capsys):
    (tmp_path/"Nb.a2f").write_text("untrusted")
    assert main(["screened-onset", str(tmp_path), "--bulk", str(tmp_path/"n3d.zip")]) == 2
    captured = capsys.readouterr()
    assert not captured.out
    assert "Unreviewed" in captured.err
