"""WB01–05. Independent dense, high-frequency and single-band controls."""
from dataclasses import replace

import numpy as np
import pytest

from wvdm_sc import multiband as mb
from wvdm_sc import screened
from wvdm_sc.evidence import inventory
from wvdm_sc.sheet_inputs import cases

B = mb.Sheets(np.array([1., 2.]), np.array([50., 120.]), np.array([[4., 6.], [6., 9.]]),
              np.array([[1., .31], [.31, .8]]), np.array([[.4, .1], [.1, .3]]))


def dense(b, temp, n):
    t = mb.KB*temp
    w = np.pi*t*(2*np.arange(n)+1)
    p = np.sqrt(b.weight)[:, None]
    def d(sign):
        z = w[:, None]+sign*w
        return b.coupling[:, None, :, None]/(1+(z[:, None, :]/b.energy[:, None, :, None])**2)
    minus, plus = d(-1)-d(1), d(-1)+d(1)
    a = np.tile(w, (len(p), 1))
    for _ in range(200):
        angle = 2*np.arctan(b.halfwidth[:, None]/a)
        a = w+t*np.einsum("injm,jm->in", minus, angle*p)/p
    g = t*angle/a
    # One aggregate high row per sheet. Use direct sums with bounded omitted mass.
    omega = np.pi*t*(2*np.arange(n, 1000000)+1)
    tail = np.sum(2*t*np.arctan(b.halfwidth[:, None]/omega)/omega, axis=1)
    remainder = b.halfwidth/(2*np.pi**2*t*(len(omega)+n-1))
    actual = mb.tail(b, t, n)
    assert np.all(tail <= actual) and np.all(actual <= tail+remainder)
    diag = np.sqrt(np.r_[g.ravel(), actual])
    interaction = np.zeros((len(diag), len(diag)))
    interaction[:g.size, :g.size] = plus.reshape(g.size, g.size)
    bands = np.r_[np.repeat(np.arange(len(p)), n), np.arange(len(p))]
    interaction -= 2*b.mu[np.ix_(bands, bands)]
    h = np.eye(len(diag))-np.outer(diag, diag)*interaction
    k = g.size
    low = h[:k,:k]-h[:k,k:]@np.linalg.solve(h[k:,k:], h[k:,:k])
    return np.eye(k)-low, np.sqrt(g)*p


def test_folded_operator_tail_and_compression():
    n = 9
    one, y = dense(B, 4., n)
    op, _ = mb.reduced(B, 4., n)
    np.testing.assert_allclose(op@np.eye(2*n), one, atol=2e-11)
    compression = np.vstack([np.diag(row) for row in y/np.linalg.norm(y, axis=0)])
    expected = compression.T@one@compression
    op, _ = mb.reduced(B, 4., n, common=True)
    np.testing.assert_allclose(op@np.eye(n), expected, atol=2e-11)
    assert np.linalg.eigvalsh(expected)[-1] <= np.linalg.eigvalsh(one)[-1]
    assert mb.leading(B, 4., n)[0] == pytest.approx(np.linalg.eigvalsh(one)[-1], abs=1e-10)


def test_one_band_matches_full_finite_solver():
    # JW03 and WB02 use different congruences. Compare crossing signs and location.
    band = screened.band_grid([-120., 120.], [1., 1.], [-120., 120.], np.full((2, 2), .3), 24)
    model = mb.Sheets(np.ones(1), np.array([120.]), np.array([[6.]]), np.array([[1.]]),
                      np.array([[.3]]))
    ref = screened.crossing(band, [6.], [1.], 64, width_k=1e-5)
    actual = mb.crossing(model, 64, width_k=1e-5)
    assert ref["lower_k"] == pytest.approx(actual["lower_k"], abs=2e-5)
    assert mb.leading(model, actual["lower_k"], 64)[0] >= 1
    assert mb.leading(model, actual["upper_k"], 64)[0] < 1


def test_unresolved_eigensolver_is_not_a_missing_material(monkeypatch):
    from scipy.sparse.linalg import ArpackNoConvergence
    from wvdm_sc.sheet_inputs import compare

    def fail(*args, **kwargs):
        raise ArpackNoConvergence("unconverged", np.array([]), None)

    monkeypatch.setattr(mb, "eigsh", fail)
    run = compare("test", B, [32])
    assert "unconverged" in run["unresolved"]
    assert "screened" not in run


def test_invalid_sheets_and_unmatched_input():
    for changes in [dict(weight=np.array([0., 1.])), dict(energy=-B.energy),
                    dict(coupling=np.triu(B.coupling)), dict(halfwidth=np.array([1.])),
                    dict(mu=np.array([[.1, .2], [.2, .1]]))]:
        with pytest.raises(ValueError):
            replace(B, **changes)
    assert list(cases([])) == []
    with pytest.raises(ValueError):
        mb.leading(B, 0., 8)
    systems = inventory()["systems"]
    records = next(r["evidence"] for r in systems.values() if
                   any(s["kind"] == "screened_width" for s in r["evidence"]))
    width, = [s for s in records if s["kind"] == "screened_width"]
    width["values"]["pressure_gpa"] = 155
    with pytest.raises(ValueError):
        list(cases(records))


def test_registry_cases_preserve_dos_conventions():
    rows = [dict(cases(s["evidence"])) for s in inventory()["systems"].values()]
    assert sorted(len(r) for r in rows if r) == [2, 6, 8]
    ca = next(r for r in rows if "three_block_full" in r)["three_block_full"]
    mg = next(r for r in rows if "forward" in r)
    def directed(b):
        return b.coupling*np.sqrt(b.weight/b.weight[:, None])
    assert directed(mg["forward"])[0, 1] == pytest.approx(.199)
    assert directed(mg["reverse"])[1, 0] == pytest.approx(.199)
    np.testing.assert_allclose(directed(mg["other_phonons_forward"]),
                               [[1.017, .213], [.156, .448]], atol=.001)
    printed = np.array([[.286,.173,.223], [.518,.315,.425], [.382,.245,.303]])
    assert np.max(abs(directed(ca)-printed)) == pytest.approx(.00668)
    assert np.linalg.eigvalsh(ca.mu)[-1] == pytest.approx(.27)


def test_row_bound_and_scale():
    from fractions import Fraction as Q
    from wvdm_sc.weak import scale, row_ceiling, UNIT_K
    from wvdm_sc.spectrum import _matrix

    rng = np.random.default_rng(74)
    for n in (2, 3, 19, 47):
        trial = 1/np.sqrt(2*np.arange(n)+1)
        for width in range(2*n):
            step = (np.arange(2*n) <= width).astype(float)
            ratios = (_matrix(step) @ trial)/trial
            assert ratios.max() <= sum(4*j/(4*j*j-1) for j in range(1, width+1))+1e-12
        mass = rng.random(5)
        freq = rng.random(5)
        rms = np.sqrt(mass@freq**2/mass.sum())
        for t in (.1, 1., 10.):
            d = mass@(1/(1+(2*np.pi*np.arange(2*n)*t/(freq[:, None]*float(UNIT_K)))**2))
            assert np.linalg.eigvalsh(_matrix(d))[-1] <= row_ceiling(mass.sum(), t/rms, 128)
    m = 8192
    count = scale(.14, m)["excluded_microkelvin_per_thz"]
    assert row_ceiling(.14, Q(count, 10**6), m) < 1
    assert row_ceiling(.14, Q(count-1, 10**6), m) >= 1


def test_signed_patch_bound():
    from wvdm_sc.weak import UNIT_K, row_ceiling
    n = 16
    idx = np.arange(n)
    q = 2*idx+1
    t = 7.
    signed = np.array([[1., -1.], [-1., -1.]])
    z = 2*np.pi*t/float(UNIT_K)*np.arange(2*n)
    d = B.coupling[..., None]/(1+(z/B.energy[..., None])**2)
    plus = d[..., abs(idx[:, None]-idx)]+d[..., idx[:, None]+idx+1]
    matrix = np.block([[signed[i,j]*plus[i,j]/np.sqrt(np.outer(q,q))
                        for j in range(2)] for i in range(2)])
    row = (d*np.sqrt(B.weight[None,:,None]/B.weight[:,None,None])).sum(axis=1)
    mass = (2*np.cumsum(row[:, :n], axis=1)-row[:, :1])/q
    matrix -= np.diag(mass.ravel())
    assert np.linalg.eigvalsh(matrix)[-1] <= row_ceiling(row[:, 0].max(), t/B.energy.max(), 1024)
