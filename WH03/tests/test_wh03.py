"""WH-03 の検査。本文とは別のパラメータも使う。"""
import mpmath as mp
import numpy as np
import pytest

import pathA as PA
import pathB as B
import regular as G
import run


@pytest.fixture(autouse=True)
def dps():
    mp.mp.dps = 50


@pytest.mark.parametrize("a,lam", [("0.2", "0.6"), ("2", "0.35")])
def test_bulk_and_closed_form(a, lam):
    bg = B.Background(a, lam)
    for l in ("0.3", "4"):
        m = B.momenta(bg, mp.mpf(l))
        assert all(abs(m["E_"+q])/m["scale_"+q] < 1e-20 for q in ("N", "R", "A", "phi"))
    m = B.momenta(bg, mp.mpf("1e-8"))
    pn, pr, _ = run.PN_formula(mp.mpf(a), mp.mpf(lam))
    assert abs(m["P_N"] - pn) < 1e-12 and abs(m["P_R"] - pr) < 1e-12
    assert abs(m["P_phi"]) < 1e-12 and max(abs(m[q]) for q in ("P_A", "Q_N", "Q_R", "Q_phi")) < 1e-5


def test_odd_extension_fails_bulk_and_flip_has_no_jump():
    m = B.momenta(B.Background("0.2", "0.6", scalar="odd"), mp.mpf("-0.5"))
    assert abs(m["E_N"])/m["scale_N"] > 1e-3
    b = B.Background("0.2", "0.6", branch=-1)
    p, q = (B.momenta(b, s*mp.mpf("1e-7"))["P_N"] for s in (1, -1))
    assert abs(p - q) < 1e-10


def test_printed_F5_fails():
    m = B.momenta(B.Background("0.2", "0.6", f5="printed"), mp.mpf("0.5"))
    assert abs(m["E_N"])/m["scale_N"] > 1e-2


def test_positivity_identity():
    """P_R>0 の証明に使う恒等式 (2-2λ+λ²)(2-λ)-λ²(4-3λ)=2(1-λ)²(λ+2)"""
    import sympy as sp
    x = sp.Symbol("x")
    assert sp.expand((2 - 2*x + x**2)*(2 - x) - x**2*(4 - 3*x) - 2*(1 - x)**2*(x + 2)) == 0


def test_pathA_matches_junction_other_parameters():
    bg = B.Background("0.2", "0.6")
    pn, pr, r0 = map(float, run.PN_formula(bg.a, bg.lam))
    r = PA.first_variation(bg, 11, L=.5, nl=12, nt=8, nth=12, nph=8)
    q = PA.predict(r["throat"], pn, pr, .4, r0)
    assert abs(q) > .1 and abs(r["total"] - q) < 1e-6


def test_pathA_tensor_code_schwarzschild():
    """Schwarzschild 計量で √-g R の成分計算が零になる。"""
    n = 3
    fun = lambda X: (0*X,)*2 + (0*X + 1,) + (0*X,)*5
    r = np.array([5., 7., 9.])
    J = np.zeros((n, 4, 3))
    h, h1, h2 = 1 - 2/r, 2/r**2, -4/r**3
    u = np.sqrt(h)
    J[:, 0] = np.array([u, h1/(2*u), h2/(2*u) - h1**2/(4*u**3)]).T
    J[:, 1] = np.array([1/u, -h1/(2*u**3), -h2/(2*u**3) + 3*h1**2/(4*u**5)]).T
    J[:, 2] = np.array([r, 0*r + 1, 0*r]).T
    J[:, 3, 0] = 1.0
    assert np.max(np.abs(PA.density(*PA.assemble(J, np.array([.7, 1.1, 2.])), fun))) < 1e-12


@pytest.mark.parametrize("kind,key", [("I", "image"), ("II", "image"), ("III", "seed")])
def test_regularisations(kind, key):
    v = G.variation(kind, 1e-5, "N", "poly-even", a=.2, lam=.6, n=300)[0]
    pn, _, r0 = map(float, run.PN_formula(mp.mpf(".2"), mp.mpf(".6")))
    b1 = r0/.6
    if key == "seed":
        pn -= -8*.2/(3*b1**3)*r0**2 + 8*.2/b1
    assert v == pytest.approx(-2*pn, rel=2e-4)


def test_israel_control():
    for r in run.job_control():
        if r["eps"] <= 1e-6:
            assert abs(r["dS"] - r["expected"]) < 1e-4
