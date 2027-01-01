"""本文と別のパラメータ・別の実装での検査。"""
import mpmath as mp
import numpy as np
import pytest

import fourd as F
from oned import first_order
from core import BG, L2, Ls, bg_arrays, dS, formal, nodes, test_fn

test_fn.__test__ = False


@pytest.fixture(autouse=True)
def dps():
    mp.mp.dps = 30


@pytest.mark.parametrize("a,lam", [(".7", ".35"), ("2.5", ".45")])
def test_first_order_form_equals_second_order_action(a, lam):
    bg = BG(a, lam)
    v = {"N": (.5, .4, .1), "A": (.3, .2, 0), "R": (.6, 0, -.4), "phi": (.2, 0, .03)}
    lp, w = nodes(1., 120)
    for s in (.03, -.03):
        one = sum(np.sum(w*(first_order(bg, e*lp, v, s, 1.) - first_order(bg, e*lp, {}, 0, 1.))) for e in (1, -1))
        assert abs(one - dS(bg, v, s)) < 1e-10


@pytest.mark.parametrize("a,lam", [(".7", ".35"), ("2.5", ".45")])
def test_lapse_exact_and_closed_forms(a, lam):
    bg = BG(a, lam)
    for s in (.2, -.05):
        assert abs(dS(bg, {"N": (1, .7, 0)}, s, .7)/s + 2*float(bg.PN)) < 1e-10
    assert abs(formal(bg, {"R": (1, 0, 0)}, .7) + 2*float(bg.PR)) < 1e-9
    assert bg.PN > 0 and bg.PR > 0 and bg.C > 0


def test_wrong_F5_is_not_linear_boundary_term(monkeypatch):
    """F5 を印刷式 y^5 にすると、台の幅を変えたときに商が変わる(喉の外の方程式が破れる)。"""
    import core
    th = core.theory

    def printed(X, a, k, **kw):
        r = list(th(X, a, k, **kw))
        y = 1/k + 0*X
        for _ in range(30):
            y = y - (y*y*(1 - k*y) + X)/(2*y - 3*k*y*y)
        r[7] = r[7]/y**2
        return tuple(r)
    monkeypatch.setattr(core, "theory", printed)
    bg = BG(".3", ".4")
    q = [dS(bg, {"N": (1, 0, 0)}, .01, L)/.01 for L in (1., .5)]
    assert abs(q[0] - q[1]) > 1e-2


def test_divergence_ignores_value_and_sign():
    bg = BG(".7", ".35")
    for s in (.1, -.1):
        for l in (1e-5, -1e-5):
            d = float((Ls(bg, np.array([l]), {"R": (.8, 1, 0)}, s, 1.) - Ls(bg, np.array([l]), {}, 0, 1.))[0])
            assert abs(abs(l)*d/s**2/float(bg.C) - 1) < 1e-2


def test_lapse_4d_is_exactly_linear():
    """N→N+sζ(t,l,Ω) の大きい振幅でも、4次元の作用差は s に比例する。"""
    bg = BG(".3", ".4")
    B = F.Bg4(bg)
    ls, wl, th, wt, prof = F.setup(7, (12, 6, 10, 6), 0, .6)
    z = prof[(0, 0)]
    e = np.eye(4, dtype=int)
    q = {}
    for s in (.1, -.05):
        t = 0.
        for i, l in enumerate(ls):
            arr = B.arrays(l, th)
            g, d, dd, f, ff = (x.copy() for x in arr)
            N = [float(c) for c in bg.jet(mp.mpf(float(l)))[0]]
            D = lambda o: s*z[1][o[0]]*z[0][o[1], i]*z[2][o[2]]*z[3][o[3]]
            n0 = N[0] + D([0]*4)
            n1 = [D(e[c]) + (N[1] if c == 1 else 0) for c in range(4)]
            g[:, 0, 0] = -n0**2
            for c in range(4):
                d[:, c, 0, 0] = -2*n0*n1[c]
                for b in range(4):
                    dd[:, c, b, 0, 0] = -2*(n1[c]*n1[b] + n0*(D(e[c] + e[b]) + (N[2] if c == b == 1 else 0)))
            t += wl[i]*np.sum(wt*(F.cov(g, d, dd, f, ff, bg.fa, bg.fk)[0] - F.cov(*arr, bg.fa, bg.fk)[0]))
        q[s] = t/s
    amp = F.AMP(z[0], ls)
    pred = -2*float(bg.PN)*amp*float(np.sum(wt*z[1][0]*z[2][0]*z[3][0]*np.sin(th)))
    assert abs(q[.1]/q[-.05] - 1) < 1e-9 and abs(q[.1]/pred - 1) < 1e-6


def test_X_positive_for_time_dependent_phi():
    bg = BG(".3", ".4")
    g, d, dd, f, ff = F.Bg4(bg).arrays(1e-6, np.array([1.2]))
    f[:, 0] = 1e-3
    assert F.cov(g, d, dd, f, ff, bg.fa, bg.fk)[1][0] > 0
    assert callable(L2)
