"""検算。解析式は別の手順(数値最適化、時間発展、別の座標、弱形式)で確かめる。"""
import compare
import model_a as A
import model_b as B
import model_c as C
import model_c2 as C2
import mpmath as mp
import numpy as np
import pytest
import sim_a
import sympy as sp
from common import KAPPA, load


# --- A ---
def test_quadratic_action_matches_principal_symbol():
    """二次作用の係数と、運動方程式の主部を直接微分したものが一致する。"""
    co, _, _ = A.quadratic_action("time")
    sym, (a, b) = A.eom_symbol()
    sub = {b: 0, a: sp.sqrt(2 * A.y * A.L4 / A.al)}
    assert sp.simplify(sym[0].subs(sub) - co["tt"]) == 0
    assert sp.simplify(sym[2].subs(sub) - co["xx"]) == 0
    assert sym[1].subs(b, 0) == 0


def test_flat_limit_and_boundaries():
    co, _, _ = A.quadratic_action("time")
    K, G = co["tt"], -co["xx"]
    assert K.subs(A.y, 0) == G.subs(A.y, 0) == 1
    assert sp.solve(K, A.y) == [sp.Rational(1, 6)] and sp.solve(G, A.y) == [sp.Rational(1, 2)]
    # 超光速かつ安定なのは 0<y<1/6 だけ
    for v in np.linspace(-1, 1, 401):
        k, g = float(K.subs(A.y, v)), float(G.subs(A.y, v))
        assert (k > 0 and g > 0 and g / k > 1 + 1e-12) == (1e-12 < v < 1 / 6)


def test_sign_flip_removes_superluminality():
    """alpha の符号を変えると(y→-y、K,G>0 の範囲)時間的背景の音速は c 以下になる。"""
    for v in (.01, .1, .3):
        assert (1 + 2 * v) / (1 + 6 * v) < 1


def test_energy_from_hamiltonian():
    """応力テンソルの密度を、正準ハミルトニアン密度 φ' ∂L/∂φ' - L と比べる。"""
    f = sp.Symbol("f", positive=True)
    L = A.P_of(f**2 / 2)
    H = sp.expand(f * L.diff(f) - L).subs(f, sp.sqrt(2 * A.y * A.L4 / A.al))
    assert sp.simplify(H * A.al / A.L4 - A.stress()["rho"]) == 0


def test_forward_amplitude_sign():
    amp, amp0, c2 = A.forward_amplitude()
    s = sp.Symbol("s")
    assert sp.simplify(amp0.diff(s, 2) - 2 * c2) == 0  # c2=-alpha/Lambda^4<0 で正値性に反する


def test_uv_example_is_subluminal():
    v = load("A")
    assert v["uv_cs"] < 1 and v["uv_vg_max"] < 1 and abs(v["uv_vph_low"] - v["uv_cs"]) < 1e-5


def test_nonlinear_pulse():
    r = sim_a.pulse()
    assert r["pulse_err"] < 1e-3


def test_front_into_vacuum_is_luminal():
    r = sim_a.front()
    assert abs(r["front_speed"] - 1) < 3e-3 and r["front_max_abs_y"] < 1e-4


def test_collision_front():
    r = sim_a.collide()
    assert abs(r["collide_front"] / r["collide_front_exact"] - 1) < 5e-3
    assert 1 < r["collide_front"] < r["collide_cs"]


def test_invalid_region_is_detected():
    with pytest.raises(FloatingPointError):
        sim_a.recover_v(np.array([.6]), np.array([0.]), np.array([.7]))


# --- B ---
def test_induced_metric_flat_and_junction():
    g = B.geometry()
    assert g["h"] == sp.diag(-1, 1, 1, 1)
    assert g["ps"] == 0 and sp.simplify(g["rho"] + g["pz"]) == 0 and g["rho"].subs(g["R"], 1) > 0
    assert sp.limit(g["rho"], g["R"], sp.oo) == 0


@pytest.mark.parametrize("a", [.1, 1.0, 2.0, np.pi])
def test_chord_by_minimisation(a):
    R = 10 / a
    assert B.shortest_bulk(a, R) / B.arc_length(a, R) == pytest.approx(B.ratio(a), rel=1e-7)


def test_pi_case():
    assert B.shortest_bulk(np.pi, 10 / np.pi) == pytest.approx(20 / np.pi, rel=1e-8)


def test_bulk_signal_causal_and_tail():
    ok, pre, tail = B.green_tail()
    assert ok and pre == 0 and tail > 0


def test_building_from_earth_never_wins():
    assert all(B.build_arrival(a, u) >= 10 - 1e-9 for a in (.5, np.pi) for u in (.3, 1.0))


# --- C ---
def test_field_equations():
    bg = C.background()
    assert bg["residual"] == sp.zeros(4) and bg["box"] == 0
    assert sp.simplify(bg["anec"] + sp.pi / (C.a * C.kap)) == 0
    assert bg["area2"] > 0


def test_wrong_profile_fails():
    """残差検査が誤りを検出できることの確認: 通常符号のスカラーでは満たされない。"""
    bg = C.background()
    assert sp.simplify((bg["rho"] + bg["pr"]).subs({C.l: 0, C.a: 1, C.kap: 1})) < 0


def test_perturbation_and_growth():
    assert all(x == 0 for x in C.perturbation())
    lam, _ = C.growth_rate()
    assert sp.simplify(C.darboux() + 3 / (1 + sp.Symbol("x") ** 2) ** 2) == 0
    neg = C.matrix_spectrum()
    assert len(neg) == 1 and np.sqrt(-neg[0]) == pytest.approx(lam, rel=1e-4)
    assert C.time_domain() == pytest.approx(lam, rel=1e-3)
    assert 1 / lam == pytest.approx(.846, abs=5e-4)  # Gonzalez et al. 表の値(文献値との比較)


def test_junction_conservation_and_limit():
    """静的な殻の釣り合い: 平坦な外側・重力加速度のない内側では σ+2p=0。L→∞ で殻は消える。"""
    sig, p, M, _, L, b = C.junction()
    assert sp.simplify(sig + 2 * p) == 0
    n = {C.a: 1, C.kap: 1}
    assert float(sig.subs({**n, L: 3})) < 0 and abs(float(sig.subs({**n, L: 1e4}))) < 1e-9
    assert KAPPA == pytest.approx(2.0766e-43, rel=1e-3)


# --- C' ---
@pytest.fixture(scope="module")
def bh():
    return {s: C2.partials(C2.reduced_lagrangian(s)) for s in (True, False)}


@pytest.mark.parametrize("seed", [True, False])
def test_beyond_horndeski_solution(bh, seed):
    bg = C2.background("0.2", "0.6", seed=seed)  # 本文とは別のパラメータ
    for n in "NAcY":
        assert abs(C2.euler_lagrange(bh[seed], n, bg, "0.2", mp.mpf("1.3"))) < 1e-40


def test_throat_needs_source(bh):
    bg = C2.background("0.2", "0.6")
    w = C2.weak_form(bh[False], bg, "0.2")
    p = float(C2.momentum(bh[False], "N", bg, "0.2", mp.mpf("1e-5")))
    assert abs(w) > 1 and w == pytest.approx(-2 * p, rel=1e-4)


def test_singular_radius_outside_throat():
    for al in (0.0, .5):
        for lm in (.1, .5, .9):
            r0, rs, _, Wi = C2.singular_radius(al, lm)
            assert rs > r0 and abs(Wi(r0)) < 1e-9
    r0, rs, *_ = C2.singular_radius(0.0, 1e-3)
    assert rs / r0 == pytest.approx(np.sqrt(1.5), rel=1e-3)  # λ→0 の解析極限


# --- 比較 ---
def test_threshold_changes_sign():
    for n, tau in ((1.13, .3), (1.57, 1.0)):
        f = compare.f_threshold(n, tau)
        assert compare.delta_static(n, f * .99, tau) < 0 < compare.delta_static(n, f * 1.01, tau)


def test_sequential_building_bound():
    rng = np.random.default_rng(1)
    for _ in range(100):
        n, f, u, td = 1 + 9 * rng.random(), rng.random(), rng.uniform(.05, 1), 5 * rng.random()
        T = compare.march(n, f, u, td, N=2001)
        assert T >= 10 - 1e-9 and T == pytest.approx(compare.march_closed(n, f, u, td), rel=1e-9)


def test_counterexample_preplaced():
    """事前に配った設備を予定時刻に動かせば(位相速度 u>c)上の不等式は破れる。仮定が必要であることの確認。"""
    assert compare.march(1.5, 1, 3.0) < 10
