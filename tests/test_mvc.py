"""統合モデルの検証: 合成経済での解析解照合、保存則、実行不可能性、回帰。"""
import numpy as np
import pytest

from shinagawa_rail import config
from shinagawa_rail.optimization.mvc import MATERIALS, Model, build, solve_lexicographic
from shinagawa_rail.paths import PROCESSED
from shinagawa_rail.preprocessing.aggregate import SECTORS, TRADABLE, Economy, load_economy

needs = pytest.mark.skipif(not (PROCESSED / "wiod2014_JPN.npz").exists(), reason="data/processed がない")
N = len(SECTORS)


def toy(M=0.0, lab=0.2, c=0.05):
    """合成経済(実在しない): 投入なし・設備なし・エネルギー不要。解析解が書ける。"""
    m = np.zeros(N)
    m[SECTORS.index("ELEC")] = M
    one = np.ones(N)
    return Economy(A=np.zeros((N, N)), c=one * c, b=one / N, k=0 * one, delta=0.05, lab=one * lab, elec=0 * one,
                   fuel=0 * one, feed=0 * one, elec_hh=0.0, fuel_hh=0.0, x=one, exp=0 * one, imp=0 * one, emp=one * lab,
                   pop=1.0, energy_emp=0.0, M=m, M_country=("",) * N)


def solve_toy(eco, **ov):
    p = config.parameters(knowledge_staff=0, reserve_margin=0, **ov)
    return Model(p, {"fusion": False, "vertical_farm": False}, {"goods": 0.0, "fuel": False, "materials": True},
                 eco).solve("P")


def test_scale_invariance_gives_zero_minimum():
    """命題1: 規模制約がなければ最小人口は 0 に退化する。"""
    assert solve_toy(toy(M=0)).P == pytest.approx(0, abs=1e-6)


def test_closed_form_minimum_population():
    """命題2: P* = F/(λ - n) , F = σ l (κM - c P) → 解析的に解いた値と一致。"""
    lab, c, M, s = 0.2, 0.05, 10.0, 0.3
    lam = config.parameters()["employment_ratio"]
    # λP = l c N P + σ l (M - cP)
    expect = s * lab * M / (lam - lab * c * N + s * lab * c)
    assert solve_toy(toy(M, lab, c), fixed_share=s).P == pytest.approx(expect, rel=1e-5)


def test_infeasible_when_labour_exceeds_supply():
    lam = config.parameters()["employment_ratio"]
    lab = 0.2
    assert solve_toy(toy(10, lab, 1.01 * lam / lab / N)).status == "infeasible"


@needs
def test_national_accounts_balance():
    t = np.load(PROCESSED / "wiod2014_JPN.npz")
    assert np.allclose(t["Zd"].sum(1) + t["Fd"].sum(1) + t["exp"], t["x"], atol=1e-3)
    e = load_economy()
    assert e.b.sum() == pytest.approx(1) and 40 < e.pop < 200


@needs
@pytest.mark.parametrize("sc,q", [("S0", 1.0), ("S1", 0.7), ("S7", 1.0), ("S8b", 1.0)])
def test_solution_conserves(sc, q):
    m = build(sc, living_standard=q)
    s = m.solve("P")
    assert s.status == "optimal" and s.detail["resid"] < 1e-6
    d, e, p = s.detail, m.eco, m.p
    # 財の収支を独立に再計算
    gap = s.x + d["D"] - d["X"] - e.A @ s.x - e.c * q * s.P - e.b * d["inv"]
    assert (gap > -1e-6 * (1 + s.x)).all()
    # 生産能力・非負性
    assert (s.x * (1 + p["reserve_margin"]) <= s.cap + 1e-6 * (1 + s.cap)).all() and (s.x >= -1e-9).all()
    # 電源の和 = 発電量, 内訳の和 = 総量, 内訳は非負
    assert d["Gs"] + d["Gf"] + d["Gi"] == pytest.approx(s.E, rel=1e-6)
    b = m.breakdown(s)
    assert sum(v for k, _, v in b if k == "power") == pytest.approx(s.E)
    assert all(v > -1e-6 * (1 + s.A + s.E) for *_, v in b)
    if d["nf"] > 0:   # 1基停止時も最大需要を満たす
        assert (round(d["nf"]) - 1) * p["fusion_unit"] >= p["peak_factor"] * d["Gf"] - 1e-5
    if sc != "S0":
        assert s.D == 0


@needs
def test_reserve_capacity_is_not_free():
    """余裕率を上げれば投資と最小人口が増える(無償の冗長性という過去の欠陥の回帰テスト)。"""
    a, b = (build("S1", living_standard=0.7, reserve_margin=r).solve("P", {"P_fix": 20.0}) for r in (0.0, 0.3))
    assert b.detail["inv"] > a.detail["inv"] * 1.02


@needs
def test_no_free_materials_under_full_closure():
    s = build("S8b").solve("P")
    assert np.allclose(s.detail["mimp"], 0) and s.detail["R"] > 0 and len(MATERIALS) == 5


@needs
def test_monotonicity():
    """仮定を厳しくすれば最小人口は減らない。"""
    f = lambda **k: build("S1", living_standard=k.pop("q", 0.7), **k).solve("P").P
    base = f()
    assert f(q=0.6) <= base <= f(q=0.8)
    assert f(automation=0.5) < base < f(scale_multiplier=2)


@needs
def test_every_sector_required_without_trade():
    s = build("S1", living_standard=0.7).solve("P")
    e = load_economy()
    for t in TRADABLE:
        i = SECTORS.index(t)
        assert s.cap[i] >= e.M[i] * (1 - 1e-6)


@needs
def test_reproducible():
    a, b = (solve_lexicographic(build("S7")) for _ in range(2))
    assert (a.P, a.A, a.E) == (b.P, b.A, b.E)


@needs
def test_regression():
    """数値回帰。パラメータを意図的に変えた場合は logs/decisions.md に理由を記録して更新する。"""
    assert build("S7").solve("P").P == pytest.approx(4.539, rel=2e-3)
    assert build("S1", living_standard=0.7).solve("P").P == pytest.approx(8.648, rel=2e-3)
    assert build("S1").solve("P").status == "infeasible"


@needs
def test_longrun_conserves_mass():
    from shinagawa_rail.simulation.longrun import run
    r = run(load_economy(), 20, 300, 2.0675, 0.9, 10)
    assert np.ptp(r.in_use + r.reserve + r.dissipated) < 1e-10
    assert min(r.capital.min(), r.reserve.min(), r.in_use.min()) >= -1e-12
