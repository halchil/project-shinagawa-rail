"""第001論文の数値実験。  使い方: uv run python experiments/run_multicell.py [EXP-101 ...](省略時は全件)

合成した接続構造と配置を使う。実在のインフラを表さず、実在施設の脆弱箇所の特定には使えない。
"""
from __future__ import annotations

import os
import sys
import time

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_v, "1")

from concurrent.futures import ProcessPoolExecutor  # noqa: E402

import networkx as nx  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from scipy.stats import qmc, rankdata  # noqa: E402

from shinagawa_rail import config  # noqa: E402
from shinagawa_rail.analysis.record import save  # noqa: E402
from shinagawa_rail.multicell import autonomy as au  # noqa: E402
from shinagawa_rail.multicell import network as nw  # noqa: E402
from shinagawa_rail.multicell import partition as pt  # noqa: E402
from shinagawa_rail.multicell import scenarios as sc  # noqa: E402
from shinagawa_rail.multicell import theory as th  # noqa: E402
from shinagawa_rail.multicell.dynamics import K, Shock, simulate, summarize  # noqa: E402
from shinagawa_rail.multicell.layers import LAYERS, TRADED, load_layers  # noqa: E402
from shinagawa_rail.paths import PROCESSED, RESULTS  # noqa: E402

SEED = config.baseline()["seed"]
WORKERS = int(os.environ.get("MCC_WORKERS", max(1, min(12, (os.cpu_count() or 2) * 3 // 4))))   # 複数の実験を同時に走らせるときは MCC_WORKERS で分け合う
SYN = "合成データ(接続・配置)+実測係数+仮定"
Q = 0.7


def pmap(f, jobs, chunk=1):
    with ProcessPoolExecutor(WORKERS) as ex:
        return list(ex.map(f, jobs, chunksize=chunk))


def flat(x):
    return pd.DataFrame([r for rows in x for r in rows])


def boot(x, stat=np.mean, n=2000, seed=0):
    x = np.asarray(x, float)
    b = stat(x[np.random.default_rng(seed).integers(0, len(x), (n, len(x)))], axis=1)
    return float(stat(x)), float(np.quantile(b, .025)), float(np.quantile(b, .975))


def _scale(u, tab, names):
    out = {}
    for j, k in enumerate(names):
        lo, hi = tab[k]["low"], tab[k]["high"]
        out[k] = np.exp(np.log(lo) + u[:, j] * np.log(hi / lo)) if tab[k]["dist"] == "loguniform" else lo + u[:, j] * (hi - lo)
    return out


# --- 静的な分割 ------------------------------------------------------------
NS = [1, 2, 4, 8, 16, 32, 64, 128, 256, 512, 1024]


def _uni(a):
    scen, P, n, cost = a
    h = pt.Haul.default(cost=cost)
    r = dict(scenario=scen, population_m=P, N=n, haul_cost=cost)
    r["labour"] = pt.cost(pt.uniform(n), P, scen, h, living_standard=Q)
    r["labour_no_haul"] = pt.cost(pt.uniform(n), P, scen, None, living_standard=Q)
    return r


def _opt(a):
    scen, P, cost, kw = a
    m, c = pt.optimal_sites(P, scen, pt.Haul.default(cost=cost), living_standard=Q, **kw)
    return dict(scenario=scen, population_m=P, haul_cost=cost, labour=c, **{f"m_{k}": v for k, v in m.items()},
                **{f"catch_{k}": P / v for k, v in m.items()}, **kw)


def exp101():
    """分割数と維持コスト(一人当たり必要労働)。"""
    jobs = [(s, P, n, 1.0) for s in ("S1", "S2") for P in (30, 100, 300, 1000, 8000) for n in NS]
    uni = pd.DataFrame(pmap(_uni, jobs, 4))
    opt = pd.DataFrame(pmap(_opt, [(s, P, 1.0, {}) for s in ("S1", "S2") for P in (30, 100, 300, 1000, 8000)]))
    thr = pd.DataFrame([dict(scenario=s, function=k, threshold_m=v) for s in ("S1", "S2")
                        for k, v in pt.threshold_population(s, living_standard=Q).items()])
    # 規模の経済が尽きない場合の解析解(構造の仮定に対する感度)
    p, eco = config.multicell(), pt.load_economy()
    xi, rows = pt.per_capita_output("S1", living_standard=Q), []
    t0 = thr.query("scenario=='S1'").set_index("function").threshold_m
    for a in (0.6, 0.7, 0.8, 0.9):
        for s in pt.TRADABLE:
            i = pt.SECTORS.index(s)
            tau = eco.A[pt.TRANS, i] * eco.lab[pt.TRANS]
            v = eco.lab[i]
            for P in (100, 1000, 8000):
                m = np.geomspace(1e-3, 1e5, 4001)
                f = v * (t0[s] * m / P) ** (1 - a) + tau * p["haul_geometry"] * np.sqrt(P * 1e6 / p["density"] / m) / p["haul_ref"]
                rows.append(dict(exponent=a, function=s, population_m=P, catchment_m=P / m[f.argmin()], xi=xi[i]))
    save("EXP-101", "文明の分割数と維持コスト", {"q": Q, "monotone_in_P": True},
         {"uniform": uni, "optimal": opt, "threshold": thr, "persistent_irs": pd.DataFrame(rows)},
         {"q": Q, "N": NS}, "仮定+実測係数")


def _best_uniform(a):
    """一律分割の最適数と、その16倍に分割したときの増分。"""
    P, scen, h, kw = a
    haul = pt.Haul.default(**h)
    c = {n: pt.cost(pt.uniform(n), P, scen, haul, living_standard=Q, **kw) for n in np.unique(np.round(np.geomspace(1, 512, 28)))}
    n = min(c, key=c.get)
    over = pt.cost(pt.uniform(16 * n), P, scen, haul, living_standard=Q, **kw)
    return dict(N_opt=n, catchment_m=P / n, labour=c[n], excess16=over / c[n] - 1, integrated=c[1] / c[n] - 1, population_m=P, **h, **kw)


def exp102():
    """最適な分割規模の条件依存性(一因子)と、パラメータ標本での頑健性。"""
    base = (1000.0, "S1", {}, {})
    one = [("基準", "-", base)]
    for name, key, vals in [("輸送費用", "cost", (0.1, 0.3, 3.0)), ("人口密度", "density", (100, 1000)), ("基準輸送距離", "ref_km", (50, 300))]:
        one += [(name, v, (1000.0, "S1", {key: v}, {})) for v in vals]
    for name, key, vals in [("エネルギー原単位", "energy_intensity", (0.7, 1.3)), ("電化係数(エネルギー費用)", "electrification", (0.4, 1.5)),
                            ("太陽光費用(エネルギー費用)", "pv_capex", (0.8, 2.5)), ("自動化率", "automation", (0.3, 0.6, 0.9)),
                            ("最小規模倍率", "scale_multiplier", (0.1, 0.3, 3.0)), ("固定労働比率", "fixed_share", (0.1, 0.6)),
                            ("研究要員", "knowledge_staff", (0.03, 0.6))]:
        one += [(name, v, (1000.0, "S1", {}, {key: v})) for v in vals]
    r1 = pd.DataFrame([dict(factor=n, value=v, **r) for (n, v, _), r in zip(one, pmap(_best_uniform, [j for *_, j in one]), strict=True)])
    tab, names = config.parameter_table(), ["scale_multiplier", "fixed_share", "knowledge_staff", "energy_intensity", "electrification", "automation", "pv_capex"]
    n = 240
    u = qmc.LatinHypercube(len(names) + 2, rng=np.random.default_rng(SEED)).random(n)
    v = _scale(u, tab, names)
    dens, hc = 100 * 10 ** u[:, -2], 0.1 * 30 ** u[:, -1]
    r2 = pd.DataFrame(pmap(_best_uniform, [(1000.0, "S1", {"density": dens[i], "cost": hc[i]}, {k: v[k][i] for k in names}) for i in range(n)], 4))
    rk = {k: float(np.corrcoef(rankdata(r2[k]), rankdata(r2.catchment_m))[0, 1]) for k in [*names, "density", "cost"]}
    save("EXP-102", "最適分割規模の条件依存性", {"rank_corr_catchment": rk, "share_excess16_over5pct": float((r2.excess16 > .05).mean()),
         "catchment_q05_50_95": np.quantile(r2.catchment_m, [.05, .5, .95]), "share_integrated_worse5": float((r2.integrated > .05).mean())},
         {"one_factor": r1, "lhs": r2}, {"n": n, "seed": SEED, "population_m": 1000}, "仮定+実測係数")


# --- 接続構造の比較 --------------------------------------------------------
ALL = ["S0", "S1", "S2", "S3", "S4", "S5", "S6", "S7", "S8", "S8b", "S9"]


def exp103():
    """S0–S9 × 14シナリオ × 48乱数(N=32)。同じ番号の乱数では配置・障害が全構造で同じ。"""
    ns = 48
    df = flat(pmap(sc.job, [(s, list(sc.SCENARIOS), 32, k, {}, 280) for s in reversed(ALL) for k in range(ns)]))
    ms = ["mean", "worst", "worst_exp", "worst_ess", "worst_cell", "min_k", "geo", "ess", "stopped_pop", "deficit", "recovery", "recovered", "caprem", "survive", "trade", "flow_km"]
    agg = df.groupby(["structure", "scenario"])[ms].agg(["mean", "std"]).reset_index()
    agg.columns = [a if not b or b == "mean" else f"{a}_sd" for a, b in agg.columns]
    pair, conv = [], []
    piv = {m: df.pivot_table(index=["scenario", "seed"], columns="structure", values=m) for m in ("worst", "mean", "worst_exp", "worst_ess")}
    for m, pv in piv.items():
        for c in sc.SCENARIOS:
            for o in ("S0", "S1", "S2", "S3", "S4", "S5", "S6", "S8", "S8b", "S9"):
                e, lo, hi = boot((pv.loc[c]["S7"] - pv.loc[c][o]).to_numpy())
                pair.append(dict(metric=m, scenario=c, versus=o, diff=e, lo=lo, hi=hi))
    for c in ("D3", "D12", "D13"):
        for k in (4, 8, 16, 32, 48):
            for s in ("S0", "S7", "S8"):
                x = piv["worst"].loc[c][s].to_numpy()[:k]
                conv.append(dict(scenario=c, structure=s, seeds=k, mean=x.mean(), se=x.std(ddof=1) / np.sqrt(k)))
    net = []
    for s in ALL[:9]:
        for k in range(8):
            d = sc.make(s, 32, k)
            net.append(dict(structure=s, seed=k, **nw.metrics(d.net), **{f"c_{a}": b for a, b in au.connectivity(d).items()},
                            duplication=d.duplication, margin_goods=d.margin[5], autonomy_1y=_iso(d, 52)))
    save("EXP-103", "接続構造の比較", {"seeds": ns, "N": 32}, {"runs": df, "summary": agg, "paired": pd.DataFrame(pair), "convergence": pd.DataFrame(conv),
         "structures": pd.DataFrame(net).groupby("structure").mean().drop(columns="seed").reset_index()}, {"N": 32, "seeds": ns, "weeks": 280}, SYN)


def _iso(d, weeks):
    """全接続を失ったときの交易可能財の自律性(層と細胞の平均、期間内の最小値)。"""
    r = simulate(d, Shock("遮断", link=lambda t: 0.0), weeks)
    return float(np.minimum.accumulate(r["sk"], 0)[-1][TRADED].mean())


def exp104():
    """文明細胞数の掃引。独立な局所障害での全体喪失リスクと、障害率ごとの最適数。"""
    big = [(s, ["D0", "D3", "D12", "D13"], n, k, {}, 140) for n in reversed(NS) for s in ("S0", "S1", "S3", "S6", "S7", "S8")
           if not (s == "S0" and n > 256) for k in range(4 if n >= 512 else 16)]
    df = flat(pmap(sc.job, big))
    risk = flat(pmap(sc.job, [(s, ["D12"], n, k, {}, 80) for n in (1, 2, 4, 8, 16, 32) for s in (["S7"] if n == 1 else ["S0", "S3", "S7", "S8"])
                              for k in range(1000, 1400)], 8))
    risk["loss"] = (risk.worst < .5).astype(float)
    rows = []
    for (s, n), g in risk.groupby(["structure", "N"]):
        e, lo, hi = boot(g.loss)
        rows.append(dict(structure=s, N=n, p_loss=e, lo=lo, hi=hi, mean_phi=g["mean"].mean(), worst=g.worst.mean(), worst_sd=g.worst.std(), n=len(g)))
    hz = flat(pmap(sc.job, [("S7", ["D12", "D13"], n, k, {"hazard_share": h}, 100) for h in (.05, .2, .4) for n in (1, 2, 4, 8, 16, 32, 64, 128) for k in range(24)], 4))
    save("EXP-104", "文明細胞数と機能維持", {"hazard_share": config.multicell()["hazard_share"]},
         {"runs": df, "by_N": df.groupby(["structure", "scenario", "N"])[["pre", "mean", "worst", "recovery", "duplication", "stopped_pop"]].mean().reset_index(),
          "risk": pd.DataFrame(rows), "hazard": hz.groupby(["hazard_share", "scenario", "N"])[["mean", "worst"]].mean().reset_index()},
         {"N": NS, "excluded": "S0 の N≥512(辺数が13万を超え計算負荷が大きい)"}, SYN)


def _grid(a):
    s, b, k, kb = a
    ov = {"self_share": s, "transport_budget": b, "capital_budget": kb}
    d = sc.make("S7", 32, k, **ov)
    out = dict(self_share=s, transport_budget=b, capital_budget=kb, seed=k, autonomy_1y=_iso(d, 52), duplication=d.duplication)
    for c in ("D0", "D2", "D3", "D12", "D13"):
        r = summarize(simulate(d, sc.shock(c, d.net, k, **ov), 150, k))
        out |= {f"worst_{c}": r["worst"], f"mean_{c}": r["mean"]}
    return out


def exp105():
    """自律性(域内生産比率)×接続性(輸送予算)の相図。"""
    S, B = np.linspace(0, 1, 9), np.geomspace(.03, 3, 9)
    df = pd.DataFrame(pmap(_grid, [(s, b, k, kb) for kb in (1.1, 1.3) for s in S for b in B for k in range(8)], 4))
    g = df.groupby(["capital_budget", "self_share", "transport_budget"]).mean().drop(columns="seed").reset_index()
    rows = []
    for kb in (1.1, 1.3):
        for c in ("D0", "D2", "D3", "D12", "D13"):
            for s in S:                      # 輸送予算を最小から最大へ増やしたときの効果
                q = df[(df.capital_budget == kb) & np.isclose(df.self_share, s)].pivot(index="seed", columns="transport_budget", values=f"worst_{c}")
                e, lo, hi = boot((q.iloc[:, -1] - q.iloc[:, 0]).to_numpy())
                rows.append(dict(capital_budget=kb, scenario=c, self_share=s, effect=e, lo=lo, hi=hi))
    save("EXP-105", "自律性と接続性の相図", {}, {"grid": g, "connect_effect": pd.DataFrame(rows)}, {"structure": "S7", "N": 32, "seeds": 8}, SYN)


# --- 自律性の時間依存 ------------------------------------------------------
def _aut(a):
    n, s, u = a
    rng = np.random.default_rng([SEED, 6])
    ov = {"self_share": s}
    slow = dict(rnd_share=.291 / 127.3, knowledge_staff=.15, generation=30.0, tfr=1.42, replacement=2.07, ict_life=6.0)
    if u is not None:
        ov |= {"reserve_scale": .25 * 16 ** u[0], "critical_tau": .005 * 20 ** u[1], "capital_budget": 1.05 + .75 * u[2], "resource_penalty": 5 ** u[3]}
        slow |= dict(knowledge_staff=.03 * 20 ** u[4], generation=25 + 10 * u[5], tfr=1.2 + 1.1 * u[6], ict_life=4 + 6 * u[7])
    d = sc.make("S7", n, 0, **ov)
    i = int(rng.integers(n))
    t = au.horizon_table(d, i, slow, years=50)
    return [dict(N=n, population_m=float(d.pop[i]), self_share=s, sample=-1 if u is None else int(u[8] * 1e6), function=f, horizon=h, T=T, A=t[a, b])
            for a, f in enumerate(au.FUNCTIONS) for b, (h, T) in enumerate(au.HORIZONS.items())]


def exp106():
    """機能別・期間別の自律性。50年より先は準定常の外挿で、不確実性が期間とともに増える。"""
    jobs = [(n, s, None) for n in (1000, 200, 32, 10) for s in (0.0, .5, 1.0) if n <= 200 or s == .5]
    U = qmc.LatinHypercube(9, rng=np.random.default_rng(SEED)).random(120)
    df = flat(pmap(_aut, jobs + [(32, .5, u) for u in U]))
    b = df[df["sample"] >= 0].groupby(["function", "horizon", "T"]).A.quantile([.05, .5, .95]).unstack().reset_index()
    b.columns = ["function", "horizon", "T", "p5", "p50", "p95"]
    save("EXP-106", "自律性の時間依存", {"population_m_at_N32": 1000 / 32}, {"central": df[df["sample"] < 0], "uncertainty": b},
         {"samples": 120, "seed": SEED, "weekly_years": 50}, SYN)


# --- 安定性 ----------------------------------------------------------------
def _renew(a):
    eta, kb, st = a
    d = sc.make(st, 8, 0, capital_budget=kb)
    o = simulate(d, Shock("更新能力", invest=lambda t: eta), 5200, 0)
    return dict(structure=st, eta=eta, capital_budget=kb, phi_100y=o["phi"][-52:].mean(), cap_100y=o["caprem"][-1])


def _recover(a):
    kb, k = a
    d = sc.make("S7", 16, k, capital_budget=kb)
    r = summarize(simulate(d, Shock("設備損失", destroy={20: np.full((16, K), .75)}), 1500, k))
    return dict(capital_budget=kb, seed=k, recovery=r["recovery"], recovered=r["recovered"], worst=r["worst"])


def exp107():
    """設備更新能力の閾値、平衡点と固有値、能力余裕と復旧時間。"""
    delta, rho = load_layers().delta, .5
    E = np.r_[np.linspace(0, .3, 13), np.linspace(.35, 1, 14)]
    full = pd.DataFrame(pmap(_renew, [(e, kb, s) for e in E for kb in (1.1, 1.3, 1.8) for s in ("S7", "S8")]))
    rows = []
    for m in (.1, .3, .8):
        for e in np.linspace(.005, 1, 200):
            h = 1.0                                             # 数値積分で解析的な平衡点と照合
            for _ in range(4000):
                h += .1 * th.renewal_rhs(h, e, m, delta, rho)
            rows.append(dict(margin=m, eta=e, h_star=th.renewal_equilibrium(e, m, delta, rho), h_numeric=h, eigenvalue=th.renewal_eigenvalue(e, m, delta, rho)))
    red = pd.DataFrame(rows)
    red["relax_years"] = 1 / red.eigenvalue.abs()
    rec = pd.DataFrame(pmap(_recover, [(kb, k) for kb in (1.02, 1.05, 1.1, 1.15, 1.2, 1.3, 1.5, 1.8) for k in range(8)]))
    far = red[(red.eta / red.margin.map(lambda m: th.eta_critical(m, delta, rho)) - 1).abs() > .1]      # 臨界点の近傍は緩和が遅く積分が収束しない
    save("EXP-107", "設備更新の分岐と復旧", {"delta": delta, "rho": rho, "eta_c": {str(m): th.eta_critical(m, delta, rho) for m in (.1, .3, .8)},
         "max_error_away_from_critical": float((far.h_star - far.h_numeric).abs().max())},
         {"network": full, "reduced": red, "recovery": rec}, {"weeks": 5200, "N": 8}, SYN)


# --- 臨界現象 --------------------------------------------------------------
def _perc(a):
    kind, n, fr, k = a
    rng = np.random.default_rng([k, n, 7])
    if kind == "ER":
        g = nx.fast_gnp_random_graph(n, 4 / (n - 1), seed=int(rng.integers(1 << 30)))
    elif kind == "MOD2":
        g = nw.build("S7", n, n * 1e4, k).graph()
    else:
        g = nw.build(kind, n, n * 1e4, k).graph()
    order, out = rng.permutation(n), []
    for f in fr:
        keep = order[int(round(f * n)):]
        cc = sorted((len(c) for c in nx.connected_components(g.subgraph(keep.tolist()))), reverse=True) or [0]
        out.append(dict(kind=kind, N=n, f=f, seed=k, giant=cc[0] / n, second=(cc[1] if len(cc) > 1 else 0) / n))
    return out


def _func(a):
    st, n, f, k, kb, tau = a
    ov = {"hazard_share": f, "capital_budget": kb, "critical_tau": tau}
    d = sc.make(st, n, k, **ov)
    rng = np.random.default_rng([k, 8])
    c = np.ones((n, K))
    c[rng.permutation(n)[:int(round(f * n))]] = 0
    o = simulate(d, Shock("割合指定の障害", cap=lambda t: c if t >= 20 else np.ones((n, K))), 124, k)
    alive = c[:, 0] > 0
    return dict(structure=st, N=n, f=f, seed=k, capital_budget=kb, tau=tau, phi=o["phi"][-10:].mean(), pop50=float((o["dead_pop"][-10:] < .5).mean()),
                goods=o["sk"][-10:, 5].mean(), alive=float(alive.mean()))


def exp108():
    """接続のパーコレーション(既知の結果との照合と有限サイズ効果)と、機能の変化の比較。"""
    fr = np.linspace(0, .98, 50)
    P = flat(pmap(_perc, [(s, n, fr, k) for s in ("ER", "S3", "S5", "S7") for n in (64, 256, 1024) for k in range(60)], 4))
    pg = P.groupby(["kind", "N", "f"])[["giant", "second"]].mean().reset_index()
    F = np.linspace(0, .9, 19)
    jobs = [(s, n, f, k, 1.3, .02) for s in ("S7", "S0") for n in (128, 32, 16) for f in F for k in range(6)]
    jobs += [("S7", 32, f, k, 1.3, t) for f in F for k in range(6) for t in (.005, .1)]
    fn = pd.DataFrame(pmap(_func, jobs, 4))
    fg = fn.groupby(["structure", "N", "tau", "f"])[["phi", "goods", "pop50"]].mean().reset_index()
    sl = [dict(kind=k, N=n, max_slope=float(np.max(-np.diff(g.sort_values("f").giant) / np.diff(np.sort(g.f)))), peak_f=float(g.loc[g.second.idxmax(), "f"]), quantity="最大連結成分")
          for (k, n), g in pg.groupby(["kind", "N"])]
    sl += [dict(kind=k, N=n, max_slope=float(np.max(-np.diff(g.sort_values("f").phi) / np.diff(np.sort(g.f)))), peak_f=float(np.sort(g.f)[np.argmax(-np.diff(g.sort_values("f").phi))]), quantity="機能維持率")
           for (k, n), g in fg[fg.tau == .02].groupby(["structure", "N"])]
    er = pg[pg.kind == "ER"].assign(scaled=lambda d: d.giant * d.N ** (1 / 3)).pivot(index="f", columns="N", values="scaled")
    cross = (er[1024] / er[64] - 1).loc[.5:.95].abs().idxmin()   # N^{1/3}スケーリングした曲線の交点
    save("EXP-108", "臨界現象と有限サイズ効果", {"er_crossing_f": float(cross), "er_theory_f": 0.75}, {"percolation": pg, "function": fg, "slopes": pd.DataFrame(sl)},
         {"er_mean_degree": 4, "seeds_percolation": 60}, "合成データ(ネットワーク)")


# --- 感度分析 --------------------------------------------------------------
GN = ["capital_budget", "transport_budget", "self_share", "reserve_scale", "critical_tau", "transport_loss", "hazard_share", "resource_penalty", "scale_exponent", "total_population"]


def _sens(a):
    i, ov = a
    out = dict(i=i, **ov)
    for st in ("S0", "S7", "S8"):
        d = sc.make(st, 32, i, **ov)
        for c in ("D3", "D12", "D13"):
            r = summarize(simulate(d, sc.shock(c, d.net, i, beta=ov["beta"]), 130, i))
            out |= {f"{st}_{c}": r["worst"], f"{st}_{c}_exp": r["worst_exp"], f"{st}_{c}_ess": r["worst_ess"], f"{st}_pre": r["pre"]}
    return out


def exp109():
    """大域感度(順位相関)と、構造の優劣の頑健性。重みの選び方も比べる。"""
    n, tab = 480, config.multicell_table()
    u = qmc.LatinHypercube(len(GN) + 1, rng=np.random.default_rng(SEED)).random(n)
    v = _scale(u, tab, GN)
    beta = .1 * 30 ** u[:, -1]
    df = pd.DataFrame(pmap(_sens, [(i, {k: float(v[k][i]) for k in GN} | {"beta": float(beta[i])}) for i in range(n)], 2))
    rk, win = [], []
    for y in ("S7_D3", "S7_D12", "S7_D13"):
        X = np.column_stack([rankdata(df[k]) for k in [*GN, "beta"]])
        R = np.column_stack([X, rankdata(df[y])])
        C = np.linalg.inv(np.corrcoef(R.T))                      # 偏順位相関
        rk += [dict(output=y, parameter=k, prcc=-C[j, -1] / np.sqrt(C[j, j] * C[-1, -1])) for j, k in enumerate([*GN, "beta"])]
    for c in ("D3", "D12", "D13"):
        for w in ("", "_exp", "_ess"):
            a, b, e = df[f"S7_{c}{w}"], df[f"S0_{c}{w}"], df[f"S8_{c}{w}"]
            win.append(dict(scenario=c, weight={"": "層の等加重", "_exp": "支出加重", "_ess": "必需加重"}[w], best_S0=((b > a + .01) & (b > e + .01)).mean(),
                            best_S7=((a > b + .01) & (a > e + .01)).mean(), best_S8=((e > a + .01) & (e > b + .01)).mean()))
    save("EXP-109", "大域感度と順位の頑健性", {"n": n}, {"samples": df, "prcc": pd.DataFrame(rk), "winners": pd.DataFrame(win)}, {"n": n, "seed": SEED}, SYN)


# --- 恒星間・文明種子 ------------------------------------------------------
def exp110():
    """供給遅延と自律の損益分岐、三つの最小規模、文明種子の質量。"""
    lay, eco, par = load_layers(), pt.load_economy(), config.parameters()
    t = np.load(PROCESSED / "wiod2014_JPN.npz")
    codes = [str(c) for c in t["codes"]]
    from shinagawa_rail.multicell.layers import MAP
    look = {c: s for s, cs in MAP.items() for c in cs}
    G = np.array([[look.get(c, "SERV") == s for c in codes] for s in LAYERS], float)
    lab = (G @ t["emp"] / 1e3) / (G @ t["x"] / 1e3)
    grow = pd.DataFrame([dict(q=q, automation=a, g=th.growth_rate(q, par["employment_ratio"], lab * (1 - a))) for q in np.arange(.2, 1.01, .1) for a in (0, .3, .6)])
    L = pd.DataFrame([dict(layer=s, population_m=P, holding=i, L_star=float(th.critical_delay(P, lay.threshold[k], .7, i)))
                      for k, s in enumerate(LAYERS) if TRADED[k] for P in (.001, .01, .1, 1, 10, 100) for i in (.02, .05, .1)])
    n = 4000
    u = qmc.LatinHypercube(9, rng=np.random.default_rng(SEED)).random(n)
    a, hold, kap = .6 + .3 * u[:, 0], .02 * 5 ** u[:, 1], .1 * 30 ** u[:, 2]
    th0 = lay.threshold[TRADED].max()
    share42 = {f"{P:g}": float((th.critical_delay(P, th0 * kap, a, hold) < 42).mean()) for P in (.001, .01, .1, 1, 10)}
    # 三つの最小規模
    base = pd.read_csv(RESULTS / "EXP-003" / "scenarios.csv").set_index(["scenario", "q"]).P_m
    st = {k: float(base[(k, .7)]) for k in ("S1", "S8a", "S8b")}
    r, T, floor = .002 + .023 * u[:, 3], 50 + 450 * u[:, 4], 1e-4 * 400 ** u[:, 5]        # 人口増加率/年、再構築年数、下限100人–4万人
    kmc = pd.read_csv(RESULTS / "EXP-006" / "samples.csv") if (RESULTS / "EXP-006" / "samples.csv").exists() else None
    target = 0.7 * 30 ** u[:, 6]                                 # 定常の最小人口: EXP-006 S8b の標本の5–95%(0.7–29百万人)を対数一様で近似
    P0 = th.seed_population(target, r, T, floor)
    ratio = P0 / target
    psi, g = .5 + .5 * u[:, 7], .08 + .3 * u[:, 8]
    sd = pd.DataFrame(dict(r=r, T=T, floor_m=floor, target_m=target, P0_m=P0, ratio=ratio, psi=psi, g=g,
                           mass=[th.seed_mass(T[i], g[i], lay.delta, psi[i], 100) for i in range(n)]))
    M = pd.DataFrame([dict(psi=p, T=x, g=gg, horizon=H, mass=th.seed_mass(x, gg, lay.delta, p, H)) for p in (.5, .8, .9, .95, .99, 1.0)
                      for x in (5, 10, 20, 30, 50, 75, 100, 150, 200, 300) for gg in (.1, .2, .4) for H in (0, 100, 1000)])
    pop = pd.DataFrame([dict(r=x, T=y, P0_m=float(th.seed_population(st["S8b"], x, y, 0))) for x in (.005, .01, .02, .03) for y in (0, 50, 100, 200, 300, 400, 500)])
    save("EXP-110", "供給遅延・三つの最小規模・文明種子", {"steady_min_m": st, "share_L_below_42y": share42, "share_ratio_outside_half_double": float(((ratio < .5) | (ratio > 2)).mean()),
         "P0_q": np.quantile(P0, [.05, .5, .95]), "share_floor_binds": float((P0 <= floor * 1.0001).mean()), "samples_file": kmc is not None,
         "mass_q": np.quantile(sd.mass, [.05, .5, .95]), "delta": lay.delta, "threshold_max_m": float(th0), "exp_ratio": float(eco.pop)},
         {"growth": grow, "critical_delay": L, "seed_samples": sd.iloc[::10], "seed_mass": M, "seed_population": pop}, {"n": n, "seed": SEED}, "解析+仮定")


# --- パレート --------------------------------------------------------------
def _pareto(a):
    i, st, n, ov = a
    d = sc.make(st, n, i % 8, **ov)
    out = dict(i=i, structure=st, N=n, **ov, autonomy_1y=_iso(d, 52), duplication=d.duplication)
    for c in ("D0", "D3", "D12", "D13"):
        r = summarize(simulate(d, sc.shock(c, d.net, i % 8), 110, i % 8))
        out |= {f"worst_{c}": r["worst"], f"pre_{c}": r["pre"]}
    e = load_layers()
    Y = e.steady(ov["capital_budget"])
    cap = e.delta * ov["capital_budget"] * (e.k * Y).sum()                      # 設備更新
    trn = 0.05 * ov["transport_budget"] * (Y * TRADED).sum() if len(d.net.edges) else 0     # 輸送網の維持(仮定: 予算1で交易可能財の5%)
    stk = 0.05 * d.reserve.sum() / d.pop.sum()                                  # 備蓄の保有費5%/年
    out["cost"] = (cap + trn + stk) / e.c.sum()
    out["robust"] = np.mean([out["worst_D3"], out["worst_D12"], out["worst_D13"]])
    return out


def nondominated(X):
    """X は小さいほど良い目的の行列。"""
    return np.array([not ((X <= x).all(1) & (X < x).any(1)).any() for x in X])


def exp111():
    """設計変数を無作為に選んだ標本からの非劣解(費用, 障害時機能, 1年自律性)。"""
    n = 1200
    u = qmc.LatinHypercube(6, rng=np.random.default_rng(SEED)).random(n)
    S = ["S0", "S1", "S2", "S3", "S4", "S5", "S6", "S7", "S8"]
    jobs = [(i, S[int(u[i, 0] * 9)], int(2 ** (1 + int(u[i, 1] * 6))), dict(self_share=float(u[i, 2]), transport_budget=float(.1 * 30 ** u[i, 3]),
             reserve_scale=float(.25 * 16 ** u[i, 4]), capital_budget=float(1.05 + .75 * u[i, 5]))) for i in range(n)]
    df = pd.DataFrame(pmap(_pareto, jobs, 4))
    ok = df.worst_D0 > .99                                     # 平常時に機能する設計だけを比べる
    df["feasible"], df["pareto"], df["pareto2"] = ok, False, False
    X = df.loc[ok, ["cost"]].assign(r=-df.robust.round(3), a=-df.autonomy_1y.round(3)).to_numpy()
    df.loc[ok, "pareto"], df.loc[ok, "pareto2"] = nondominated(X), nondominated(X[:, :2])
    save("EXP-111", "多目的設計の非劣解", {"n": n, "feasible": int(ok.sum()), "pareto": int(df.pareto.sum()), "by_structure": df[df.pareto].structure.value_counts().to_dict(),
         "feasible_by_structure": df[ok].structure.value_counts().to_dict()}, {"designs": df}, {"n": n, "seed": SEED}, SYN)


def exp113():
    """最適な細胞数と、資源の偏在・障害率・予算の関係(判定基準の固定後に、H4の「資源分布」を評価するため追加)。"""
    Ns, ks = (1, 2, 4, 8, 16, 32, 64, 128), 24
    cases = [("障害率", "hazard_share", v) for v in (.05, .2, .4)] + [("資源偏在(設備費倍率)", "resource_penalty", v) for v in (1, 2, 5)] + [("総人口", "total_population", v) for v in (100, 1000, 8000)]
    df = pd.concat([flat(pmap(sc.job, [("S7", ["D0", "D12"], n, k, {key: v}, 90) for n in Ns for k in range(ks)], 4)).assign(factor=f, value=v) for f, key, v in cases])
    rows = []
    for (f, v), g in df.groupby(["factor", "value"]):
        q = g.pivot_table(index="seed", columns="N", values="worst", aggfunc="mean")     # 平常時と障害時の最悪Φの平均
        rng, best = np.random.default_rng(0), []
        for _ in range(1000):
            best.append(q.columns[q.iloc[rng.integers(0, len(q), len(q))].mean().argmax()])
        rows += [dict(factor=f, value=v, N=n, score=q[n].mean(), N_opt=int(q.mean().idxmax()), N_opt_lo=int(np.quantile(best, .025)), N_opt_hi=int(np.quantile(best, .975))) for n in Ns]
    save("EXP-113", "最適な細胞数の条件依存(動的)", {}, {"scores": pd.DataFrame(rows)}, {"seeds": ks, "structure": "S7", "weeks": 90}, SYN)


def exp112():
    """検証: MVC-R1 との一致、整数緩和、質量収支、自律性の閉形式、週数の刻み。"""
    from shinagawa_rail.optimization.mvc import build
    rows = []
    for s in ("S1", "S2", "S7"):
        P = build(s, living_standard=Q).solve("P").P                       # MVC-R1 の最小人口
        lam = config.parameters()["employment_ratio"]
        c = pt.cost(pt.uniform(1), P, s, None, relax=False, living_standard=Q)      # そこでは必要労働=供給可能労働
        rows.append(dict(check="N=1でMVC-R1と一致", case=s, value=c, reference=lam, error=c / lam - 1))
    for P in (30, 300):
        for n in (1, 4, 16):
            a, b = (pt.cost(pt.uniform(n), P, "S7", pt.Haul.default(), relax=r, living_standard=Q) for r in (False, True))
            rows.append(dict(check="整数条件の緩和", case=f"S7 Π={P} N={n}", value=a, reference=b, error=a / b - 1))
    for st in ("S0", "S3", "S7", "S8"):
        for c in ("D1", "D3", "D5", "D13"):
            d = sc.make(st, 32, 1)
            rows.append(dict(check="質量収支", case=f"{st} {c}", value=simulate(d, sc.shock(c, d.net, 1), 120, 1, check=True)["mass_error"], reference=0, error=0))
            rows[-1]["error"] = rows[-1]["value"]
    df = pd.DataFrame(rows)
    save("EXP-112", "検証", {k: float(g.error.abs().max()) for k, g in df.groupby("check")}, {"checks": df}, {}, "検証")


def main():
    want = sys.argv[1:] or [f"EXP-{i}" for i in range(101, 114)]
    for w in want:
        t = time.time()
        globals()[f"exp{w[-3:]}"]()
        print(w, f"{time.time() - t:.1f}s", flush=True)


if __name__ == "__main__":
    main()
