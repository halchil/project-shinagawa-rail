"""本文と別のパラメータでの検査。保存済みの結果の主張は build_paper.py が照合する。"""
import pytest
from bg import Geo, Jet, mp, mpf
from checks import residuals
from models import C, DD, ellis
from stability import original_system, reduce, speeds


def test_jet_division_at_common_zero():
    x = Jet([0, 1, 0, 0, 0, 0])
    q = (x*x*x + 2*x)/x
    assert q.c[0] == 2 and q.c[2] == 1


@pytest.mark.parametrize("a,lam", [("0.7", "0.3"), ("0.02", "0.15")])
def test_metric_series_matches_function(a, lam):
    g = Geo(a, lam)
    R = g.R(mpf("0.8"), 12)
    d = R.d()*R.d() - g.g(R)
    assert max(abs(c) for c in d.c) < mpf(10)**-40
    N, R = g.NR(0, 8)
    assert abs(R.c[1]) < mpf(10)**-20
    assert abs(g.r0**2*2*(R.c[2]/R.c[0] - N.c[2]/N.c[0]) - g.D()) < mpf(10)**-40


@pytest.mark.parametrize("a,lam,b", [("0.7", "0.3", 2), ("0.02", "0.15", 0)])
@pytest.mark.parametrize("l", ["0", "0.4", "-0.4", "7"])
def test_candidates_solve_all_equations(a, lam, b, l):
    g = Geo(a, lam)
    for m in (C(g, b), DD(g, 2, "0.2")):
        assert max(residuals(m.coeff(mpf(l), 10), None, l)) < 1e-30


def test_wrong_function_is_detected():
    """b4 を1%変えると残差に出る(残差の検査が空でないことの確認)。"""
    q = DD(Geo("0.7", "0.3"), 2, "0.2").coeff(mpf("0.4"), 10)
    q["b4"] = q["b4"]*mpf("1.01")
    assert max(residuals(q, None, "0.4")) > 1e-3


def test_ellis_is_ghost_and_luminal():
    s = speeds(ellis(mpf("0.7")))
    assert not s["ghost_free"]
    assert all(abs(v - 1) < 1e-10 for v in s["cr2"] + s["ca2"])


def test_reduction_consistency():
    """縮約で消えるべき項が消える:a² の係数、拘束に残る微分、完全平方、ψ''²。"""
    info = {}
    reduce(C(Geo("0.7", "0.3"), 2).coeff(mpf("0.9"), 14), 1, 20, info)
    assert info["aa"] < 1e-30 and max(info["rest"].values()) < 1e-30
    assert info["square"] < 1e-25 and info["psi2"] < 1e-20


def test_tensor_speed_and_throat_value():
    g = Geo("0.7", "0.3")
    q = C(g, 2).coeff(0, 12)
    assert abs(q["b4"].v/q["p0"].v - g.D()) < 1e-30
    s = speeds(DD(g, 2, "0.2").coeff(mpf("0.5"), 12))
    q = DD(g, 2, "0.2").coeff(mpf("0.5"), 12)
    assert min(abs(v - 1/q["b4"].v) for v in s["cr2"]) < 1e-8


def test_original_system_regular_at_throat():
    q = DD(Geo("0.7", "0.3"), 2, "0.2").coeff(0, 12)
    M0 = original_system(q, mpf(1)/4, 6)[0]
    M1 = original_system(DD(Geo("0.7", "0.3"), 2, "0.2").coeff(mpf("1e-6"), 12), mpf(1)/4, 6)[0]
    assert mp.norm(M0 - M1, mp.inf) < 1e-3
