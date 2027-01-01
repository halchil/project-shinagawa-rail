"""本文と別のパラメータ・別の実装での検査。"""
import mpmath as mp
import numpy as np
import pytest

import local4d as D
import model as m
import numeric as n


@pytest.fixture(autouse=True)
def dps():
    mp.mp.dps = 45


@pytest.mark.parametrize("a,lam", [("0.7", "0.35"), ("2.5", "0.45")])
def test_right_is_solution_and_E2_matches_closed_form(a, lam):
    bg = m.BG(a, lam)
    for l in ("0.2", "3"):
        l = mp.mpf(l)
        assert all(abs(e)/s < 1e-20 for e, s in n.residual(bg, l, "E1", 3).values())
        e = n.residual(bg, -l, "E2", 3)["N"][0]
        assert abs(e/bg.E2N(l) - 1) < 1e-20 and e > 0


def test_perturbed_theory_is_detected():
    bg = m.BG("0.3", "0.4")
    ref = n.residual(bg, mp.mpf(".5"), "E1", 3)["N"][0]
    bg.k = bg.k*(1 + mp.mpf("1e-6"))
    assert abs(n.residual(bg, mp.mpf(".5"), "E1", 3)["N"][0]) > 1e6*abs(ref)


def test_small_alpha_residual_vanishes_linearly():
    r = [n.residual(m.BG(a, "0.4"), mp.mpf("-.5"), "E2", 3)["N"][0]/mp.mpf(a) for a in ("1e-4", "1e-5")]
    assert abs(r[0]/r[1] - 1) < 1e-3


def test_lower_bound_random():
    rng = np.random.default_rng(0)
    for _ in range(400):
        lam = mp.mpf(rng.uniform(.01, .99))
        b = m.BG(mp.mpf(rng.uniform(1e-4, 1))/(lam*(2 - lam))**3, lam)
        l = mp.mpf(10**rng.uniform(-3, 2))
        r = mp.sqrt(b.r0**2 + l*l)
        u = b.u(r)
        assert b.E2N(l) >= 32*b.a*l*u*(1 - u)**2/r**3*(1 - mp.mpf(10)**-30) > 0


def test_4d_density_flat_and_schwarzschild_control():
    """α=0, φ なしに相当する対照:G4=1 で他を零にすると Schwarzschild 外部の δg_tt 変分は零。"""
    one = lambda X: (0, 0, 1 + 0*X, 0, 0, 0, 0, 0)
    f = D.functions
    try:
        D.functions = lambda X, a, k, p: one(X)
        old = D.background

        def sch(bg, ls, ext):
            out = []
            for l in ls:                                               # 等方でない座標 r=4+l
                r = 4 + l
                h = 1 - 2/r
                out.append([[h, 2/r**2, -4/r**3], [1/h, -2/r**2/h**2, 4/r**3/h**2 + 8/r**4/h**3], [r*r, 2*r, 2], [1., 0, 0]])
            return np.array(out)
        D.background = sch
        r = D.local_variation("0.3", "0.4", "E1", .5)
        assert abs(r["total"]) < 1e-11 < r["size"]
    finally:
        D.functions, D.background = f, old


def test_direct_vs_mapped_X():
    bg = m.BG("0.9", "0.5")
    for l in ("0.01", "2"):
        l = mp.mpf(l)
        N, A, R, p = n.fields(bg, l, "E1")(l)
        y = (1 - N)/(mp.sqrt(2)*R)
        assert abs(-p*p/A**2/2 + y*y*(1 - bg.k*y)) < 1e-35
