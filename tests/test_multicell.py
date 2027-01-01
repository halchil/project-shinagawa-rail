"""MCC-R1 の検証: 単位、保存則、孤立・全結合・N=1・容量0の極限、解析解、再現性、判定。"""
from dataclasses import replace

import numpy as np
import pytest

from shinagawa_rail import config
from shinagawa_rail.multicell import autonomy as au
from shinagawa_rail.multicell import network as nw
from shinagawa_rail.multicell import partition as pt
from shinagawa_rail.multicell import scenarios as sc
from shinagawa_rail.multicell import theory as th
from shinagawa_rail.multicell.dynamics import K, Shock, capital_units, design, simulate, summarize
from shinagawa_rail.multicell.layers import LAYERS, TRADED, load_layers
from shinagawa_rail.optimization.mvc import build
from shinagawa_rail.paths import PROCESSED

pytestmark = pytest.mark.skipif(not (PROCESSED / "wiod2014_JPN.npz").exists(), reason="data/processed がない")
KINDS = ["S0", "S1", "S2", "S3", "S4", "S5", "S6", "S7"]


@pytest.fixture(scope="module")
def d7():
    return sc.make("S7", 16, 1)


# --- 静的モデル ---
def test_single_cell_equals_mvc_r1():
    """命題1: N=1、輸送補正なしなら MVC-R1 と一致する。"""
    P = build("S1", living_standard=0.7).solve("P").P
    assert pt.cost(pt.uniform(1), P, "S1", None, relax=False, living_standard=0.7) == pytest.approx(config.parameters()["employment_ratio"], rel=1e-9)


def test_duplication_is_free_below_threshold_count():
    """命題2: 各拠点の供給人口が P_s 以上なら、複製しても必要労働は増えない(輸送なし)。"""
    P, t = 1000.0, pt.threshold_population("S1", living_standard=0.7)
    m = {s: max(1, np.floor(P / v * .98)) for s, v in t.items()}
    a, b = (pt.cost(x, P, "S1", None, living_standard=0.7) for x in (pt.uniform(1), m))
    assert b == pytest.approx(a, rel=1e-6)
    assert pt.cost({s: 4 * v for s, v in m.items()}, P, "S1", None, living_standard=0.7) > a * 1.05


def test_integer_relaxation_is_lower_bound():
    a, b = (pt.cost(pt.uniform(4), 100, "S7", pt.Haul.default(), relax=r, living_standard=0.7) for r in (False, True))
    assert b <= a * (1 + 1e-6) and a == pytest.approx(b, rel=1e-3)


def test_haul_units():
    """距離 = 0.38√(面積): 100万人・100人/km² なら面積1万km²、38km。拠点数4倍で半分。"""
    h = pt.Haul(100, .38, 100)
    assert h.distance(1, 1) == pytest.approx(38) and h.distance(1, 4) == pytest.approx(19)


# --- 層の経済 ---
def test_layer_economy_units_and_balance():
    """Y = AY + c + δβ b kᵀY。産出の単位は十億$/年/百万人(=千$/人/年)。"""
    e = load_layers()
    for beta in (1.0, 1.3):
        Y = e.steady(beta)
        assert Y == pytest.approx(e.A @ Y + e.c + e.delta * beta * e.b * (e.k @ Y))
    assert e.b.sum() == pytest.approx(1) and (e.A.sum(0) < 1).all() and 20 < e.c.sum() < 60


def test_scale_curve():
    assert capital_units(2, 1, .7) == pytest.approx(2)
    assert capital_units(.1, 1, .7) == pytest.approx(.1**.7) and capital_units(0, 1, .7) == 0


# --- 動的モデル ---
@pytest.mark.parametrize("kind", ["S0", "S3", "S7", "S8"])
@pytest.mark.parametrize("shock", ["D1", "D3", "D13"])
def test_mass_balance_all_layers(kind, shock):
    """全資源層で 在庫変化 = 生産 − 利用 − 輸送損失 − 溢れ。電力・燃料の層を含むためエネルギー収支も兼ねる。"""
    d = sc.make(kind, 16, 2)
    assert simulate(d, sc.shock(shock, d.net, 2), 60, 2, check=True)["mass_error"] < 1e-12


def test_equal_budgets_across_structures():
    ds = [sc.make(k, 16, 0) for k in [*KINDS, "S8"]]
    tot = [d.kval.sum() for d in ds]
    assert tot == pytest.approx([tot[0]] * len(ds), rel=1e-2)
    km = [(d.ecap * d.net.length[:, None]).sum() for d in ds[:-1]]
    assert km == pytest.approx([km[0]] * len(km), rel=1e-6)
    assert ds[-1].ecap.size == 0 and {round(d.pop.sum(), 6) for d in ds} == {1000.0}


def test_flow_conservation_potential(d7):
    """流れの発散は注入量(成分平均との差)に等しい。"""
    from shinagawa_rail.multicell.dynamics import potential
    X, one, B, w = potential(d7.net)
    inj = np.random.default_rng(0).normal(size=d7.net.n)
    inj -= inj.mean()
    f = w * (B @ (X @ inj))
    assert B.T @ f == pytest.approx(inj, abs=1e-9)


def test_isolated_cells_do_not_interact():
    """完全独立型: 1細胞の停止は他の細胞の経過を変えない。"""
    d = sc.make("S8", 8, 0)
    cap = np.ones((8, K))
    cap[0] = 0
    a = simulate(d, None, 60, record=True)["cells"]
    b = simulate(d, Shock(cap=lambda t: cap if t >= 20 else np.ones((8, K))), 60, record=True)["cells"]
    assert b[:, 1:] == pytest.approx(a[:, 1:]) and b[-1, 0] < a[-1, 0] - .1


def test_full_link_loss_equals_isolation(d7):
    """接続容量0は、孤立した細胞を個別に計算した結果と一致する。"""
    o = simulate(d7, Shock(link=lambda t: 0.0), 80, record=True)["cells"]
    for i in (0, 5):
        assert o[:, i] == pytest.approx(simulate(au.isolate(d7, i), None, 80, record=True)["cells"][:, 0], abs=1e-9)


def test_single_cell_steady_state_is_full_function():
    o = simulate(sc.make("S0", 1, 0), None, 520)
    assert o["phi"].min() == pytest.approx(1, abs=1e-6)


def test_zero_capacity_stops_function():
    """生産能力0では必需・支出加重の機能が失われる。鉱物は使う産業が先に止まるため在庫に残り、等加重Φの下限になる(既知の限界 IS-023)。"""
    d = sc.make("S7", 8, 0)
    o = simulate(d, Shock(cap=lambda t: np.zeros(K)), 300)
    assert o["phi_ess"][-1] < 1e-6 and o["phi_exp"][-1] < .01
    idle = LAYERS.index("MINERAL")
    assert np.delete(o["sk"][-1], idle).max() < .05 and o["sk"][-1][idle] == pytest.approx(1)


def test_phi_and_stocks_bounded(d7):
    for c in sc.SCENARIOS:
        o = simulate(d7, sc.shock(c, d7.net, 1), 80, 1)
        assert (o["sk"] >= 0).all() and (o["sk"] <= 1 + 1e-12).all() and (o["final_S"] >= 0).all()


def test_seed_reproducibility():
    a, b, c = (sc.job(("S7", ["D12", "D13"], 16, k, {}, 60)) for k in (3, 3, 4))
    assert a == b and a != c


def test_transport_budget_helps_or_equal():
    r = [summarize(simulate(d := sc.make("S7", 16, 0, transport_budget=b), sc.shock("D12", d.net, 0), 80))["worst"] for b in (.05, 3)]
    assert r[1] > r[0]


# --- ネットワーク ---
@pytest.mark.parametrize("n", [2, 16, 33])
def test_networks_connected_and_same_positions(n):
    nets = {k: nw.build(k, n, 1e6, 5) for k in [*KINDS, "S8"]}
    for k, g in nets.items():
        assert nw.metrics(g)["components"] == (n if k == "S8" else 1), k
        assert np.array_equal(g.pos, nets["S0"].pos)
    assert len(nets["S0"].edges) == n * (n - 1) // 2 and len(nets["S8"].edges) == 0


def test_complete_graph_algebraic_connectivity():
    assert nw.metrics(nw.build("S0", 12, 1e6, 0))["algebraic_connectivity"] == pytest.approx(12)


# --- 自律性 ---
def test_autonomy_range_and_zero_demand():
    assert np.isnan(au.autonomy([1, 1], [0, 0]))
    assert au.autonomy([2, .5], [1, 1]) == .5 and au.autonomy([5], [1]) == 1


def test_autonomy_closed_form():
    """命題4: 供給0.6、需要1、備蓄2 なら 5期間もち、その後は0.6。"""
    f = lambda T: au.closed_form(.6, 1, 2, T)
    assert f(4.99) == 1 and f(5.01) == .6 and np.isnan(au.closed_form(1, 0, 0, 1))
    s, got = 2.0, []
    for _ in range(100):                                      # 刻み0.1の在庫計算と照合
        use = min(.1, s + .06)
        s += .06 - use
        got.append(use / .1)
    assert au.autonomy(got[:49], [1] * 49) == pytest.approx(1) and au.autonomy(got, [1] * 100) == pytest.approx(.6)


def test_horizon_table_monotone(d7):
    slow = dict(rnd_share=.291 / 127.3, knowledge_staff=.15, generation=30.0, tfr=1.42, replacement=2.07, ict_life=6.0)
    t = au.horizon_table(d7, 0, slow, years=2)
    assert t.shape == (9, 9) and np.nanmin(t) >= 0 and np.nanmax(t) <= 1
    assert (np.diff(t[[0, 1, 2, 3, 4, 5, 7, 8]], axis=1) <= 1e-9).all()


# --- 縮約モデル ---
@pytest.mark.parametrize("m", [.1, .8])
def test_renewal_bifurcation(m):
    """命題5: 閾値の下では0、上では正の平衡点。平衡点で右辺が0、固有値が負。"""
    dl, rho = .073, .5
    ec = th.eta_critical(m, dl, rho)
    assert th.renewal_equilibrium(ec * .99, m, dl, rho) == 0 < th.renewal_equilibrium(ec * 1.01, m, dl, rho)
    for e in np.linspace(ec * 1.05, 1, 20):
        h = th.renewal_equilibrium(e, m, dl, rho)
        assert th.renewal_rhs(h, e, m, dl, rho) == pytest.approx(0, abs=1e-12) and th.renewal_eigenvalue(e, m, dl, rho) < 0


def test_failure_distribution_matches_simulation():
    n, p = 8, .3
    x = 1 - (np.random.default_rng(0).random((200_000, n)) < p).mean(1)
    mean, var, allfail = th.failure_distribution(n, p)
    assert x.mean() == pytest.approx(mean, abs=2e-3) and x.var() == pytest.approx(var, rel=.02)
    assert (x == 0).mean() == pytest.approx(allfail, abs=1e-4)


def test_critical_delay_and_seed():
    assert th.critical_delay(100, 10, .7, .05) == 0                       # 規模が足りれば常に自給
    L = th.critical_delay(1, 10, .7, .05)
    assert 1 + .05 * L == pytest.approx(10**.3)
    assert th.seed_mass(50, .05, .07, 1) == np.inf and th.seed_mass(1e4, .2, .07, 1) == pytest.approx(0, abs=1e-9)
    assert th.seed_population(2.0, .01, 100, 0) == pytest.approx(2 * np.exp(-1))


def test_growth_rate_zero_is_steady_state():
    """成長率gの式に g を代入すると固有値が1になる。"""
    e = load_layers()
    lab = np.full(K, .008)
    g = th.growth_rate(.5, .54, lab)
    M = e.A + (e.delta + g) * np.outer(e.b, e.k) + .5 * np.outer(e.c, lab) / .54
    assert np.abs(np.linalg.eigvals(M)).max() == pytest.approx(1, abs=1e-6)


def test_design_shares_sum_to_total(d7):
    assert d7.need.shape == (16, K) and len(LAYERS) == K and not TRADED[-1]
    half = design(d7.net, seed=1, self_share=1.0)
    assert half.cap[:, 0] == pytest.approx(np.full(16, half.cap[0, 0]))
    assert replace(d7).tau == config.multicell()["critical_tau"]
