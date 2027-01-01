"""擾乱シナリオと接続構造の生成・最適化。擾乱の大きさと期間はすべて仮定(根拠区分C)。"""
from __future__ import annotations

import numpy as np

from shinagawa_rail import config
from shinagawa_rail.multicell import network as nw
from shinagawa_rail.multicell.dynamics import K, Shock, design, simulate, summarize
from shinagawa_rail.multicell.layers import LAYERS

ON = 20
SCENARIOS = {
    "D0": "平常", "D1": "外部供給の一時停止(12週)", "D2": "長期の物流制限(容量0.3倍, 3年)", "D3": "広域災害(近接25%の細胞)",
    "D4": "エネルギー供給3割減(2年)", "D5": "輸送費用の増大(恒久)", "D6": "人口減少(5年で生産者15%減, 需要8%減)",
    "D7": "設備更新能力の低下(0.3倍, 5年)", "D8": "空間的に相関する単一資源の供給障害(26週)", "D9": "技術進歩(能力+2%/年)",
    "D10": "高度自動化(能力+20%, 電力需要増)", "D11": "大規模エネルギー供給(能力2倍)", "D12": "独立な局所障害(26週)", "D13": "交易を通じて伝播する障害"}


def area(p) -> float:
    return p["total_population"] * 1e6 / p["density"]


def pulse(a, b, v):
    return lambda t: v if a <= t < b else 1.0


def shock(code: str, net, seed: int, **ov) -> Shock:
    p, n = config.multicell(**{k: v for k, v in ov.items() if k in config.multicell_table()}), net.n
    rng = np.random.default_rng([seed, 5])
    f, one = p["hazard_share"], np.ones((n, K))
    near = lambda m: np.argsort(np.linalg.norm(net.pos - net.pos[rng.integers(n)], axis=1))[:max(1, int(round(m * n)))]
    col = lambda ks, v: np.array([v if s in ks else 1.0 for s in LAYERS])
    if code == "D0":
        return Shock()
    if code == "D1":
        return Shock(code, link=pulse(ON, ON + 12, 0.0))
    if code == "D2":
        return Shock(code, link=pulse(ON, ON + 156, 0.3))
    if code == "D3":
        hit = near(0.25)
        h = one.copy()
        h[hit] = 0.3
        e = np.isin(net.edges, hit).any(1) if len(net.edges) else np.zeros(0, bool)
        lk = np.where(e, 0.3, 1.0)
        return Shock(code, destroy={ON: h}, link=lambda t: lk if ON <= t < ON + 26 else np.ones(len(lk)))
    if code == "D4":
        c = col(("ELEC", "FUEL"), 0.7)
        return Shock(code, cap=lambda t: c if ON <= t < ON + 104 else np.ones(K))
    if code == "D5":
        return Shock(code, link=pulse(ON, 10**9, 0.6), link_loss=5.0)
    if code == "D6":
        r = lambda t: np.clip((t - ON) / 260, 0, 1)
        return Shock(code, labour=lambda t: 1 - 0.15 * r(t), demand=lambda t: 1 - 0.08 * r(t))
    if code == "D7":
        return Shock(code, invest=pulse(ON, ON + 260, 0.3))
    if code == "D8":
        c = one.copy()
        c[near(f), rng.integers(K - 1)] = 0.0
        return Shock(code, cap=lambda t: c if ON <= t < ON + 26 else one)
    if code == "D9":
        return Shock(code, labour=lambda t: 1 + 0.02 * max(0, t - ON) / 52)
    if code == "D10":
        c = col(("ELEC",), 1.2 / 1.2 / 1.1) * 1.2
        return Shock(code, cap=lambda t: c if t >= ON else np.ones(K))
    if code == "D11":
        c = col(("ELEC", "FUEL"), 2.0)
        return Shock(code, cap=lambda t: c if t >= ON else np.ones(K))
    if code == "D12":
        k = rng.random(n) < f
        c = np.where(k[:, None], 0.0, one)
        return Shock(code, cap=lambda t: c if ON <= t < ON + 26 else one)
    if code == "D13":
        return Shock(code, contagion=dict(seed_share=0.05, beta=ov.get("beta", 1.0), weeks=8, immune=52, damage=0.7, membrane=ov.get("membrane", 0.0)))
    raise KeyError(code)


def make(structure: str, n: int, seed: int, **ov):
    """構造名から設計を作る。S0 は域内生産比率0、S8 は1。S8b は S8 の未使用輸送予算を備蓄に振り替えたもの。"""
    ov = {k: v for k, v in ov.items() if k in config.multicell_table()}
    p = config.multicell(**ov)
    kind = "S8" if structure == "S8b" else structure
    net = optimise(n, seed, **ov) if kind == "S9" else nw.build(kind, n, area(p), seed)
    s = {"S0": 0.0, "S8": 1.0}.get(kind)
    return design(net, s=s, seed=seed, budget_to_stock=structure == "S8b", **ov)


TRAIN = ("D3", "D12", "D13")


def optimise(n, seed, iters=40, weeks=110, **ov):
    """S9: 辺の付け替えの山登り。訓練用の擾乱は評価用と異なる乱数を使う。大域最適の保証はない。"""
    p, rng = config.multicell(**ov), np.random.default_rng([seed, 9])

    def score(net):
        d = design(net, seed=seed, **ov)
        v = [summarize(simulate(d, shock(c, net, 10_000 + seed * 10 + r, **ov), weeks, 10_000 + seed * 10 + r)) for c in TRAIN for r in (0, 1)]
        return np.mean([0.5 * x["mean"] + 0.5 * x["worst"] for x in v])

    best = nw.build("S7", n, area(p), seed)
    if n < 3:
        return best
    sb = score(best)
    for _ in range(iters):
        e = [tuple(x) for x in best.edges.tolist()]
        for _ in range(rng.integers(1, 4)):
            if rng.random() < 0.5 and len(e) > n - 1:
                e.pop(rng.integers(len(e)))
            a, b = rng.choice(n, 2, replace=False)
            e.append((int(a), int(b)))
        cand = nw.make(best.pos, nw._connect(np.linalg.norm(best.pos[:, None] - best.pos[None], axis=2), e), best.module)
        sc = score(cand)
        if sc > sb:
            best, sb = cand, sc
    return best


def job(a) -> dict:
    """並列実行の単位: (構造, シナリオ, N, 乱数シード, パラメータ, 週数)。"""
    st, codes, n, seed, ov, weeks = a
    d = make(st, n, seed, **ov)
    rows = []
    for c in codes:
        o = simulate(d, shock(c, d.net, seed, **ov), weeks, seed)
        rows.append(dict(structure=st, scenario=c, N=n, seed=seed, **{k: v for k, v in ov.items()},
                         **summarize(o, ON), duplication=d.duplication, edges=len(d.net.edges)))
    return rows
