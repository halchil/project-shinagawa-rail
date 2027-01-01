"""第001論文を組み立てる: sections/*.md + results/ → 判定 → paper_ja.md / .tex / .pdf, abstract_en.md, tables/, appendix/

数値は {{key}} を values() の値で置換し、仮説の判定は judge() が configs/hypotheses_001.yaml の固定基準で行う。
使い方: uv run python scripts/build_paper_001.py [--no-pdf]
"""
import csv
import json
import re
import shutil
import subprocess
import sys

import numpy as np
import pandas as pd
import yaml

from shinagawa_rail import config
from shinagawa_rail.multicell import theory as th
from shinagawa_rail.multicell.layers import LAYER_JA, LAYERS, TRADED, load_layers
from shinagawa_rail.multicell.network import STRUCTURES
from shinagawa_rail.multicell.partition import RND, SECTORS, TR, TRANS
from shinagawa_rail.multicell.scenarios import SCENARIOS
from shinagawa_rail.paths import CONFIGS, RESULTS, ROOT
from shinagawa_rail.preprocessing.aggregate import load_economy

sys.stdout.reconfigure(encoding="utf-8")
PAPER = ROOT / "papers/001_multicellular_civilization"
T = lambda e, t: pd.read_csv(RESULTS / f"EXP-{e}" / f"{t}.csv")
J = lambda e: json.loads((RESULTS / f"EXP-{e}" / "summary.json").read_text(encoding="utf-8"))
pct = lambda v, d=0: f"{v * 100:.{d}f}%"
sig = lambda v, n=3: f"{float(f'{v:.{n}g}'):,.10g}"
md = lambda head, rows: "| " + " | ".join(head) + " |\n|" + "---|" * len(head) + "\n" + "\n".join("| " + " | ".join(map(str, r)) + " |" for r in rows)
FJ = {"AGR": "農業", "FOOD": "食品", "LIGHT": "軽工業", "CHEM": "化学", "MINR": "窯業", "METAL": "金属", "ELEC": "電子・電機", "MACH": "機械", "RND": "研究開発"}


def fit_columns(txt: str) -> str:
    """表の区切り行の長さを列の内容に比例させる(pandoc は長い表の列幅をこの比で決める)。"""
    wid = lambda s: sum(2 if ord(c) > 255 else 1 for c in re.sub(r"\[@[^\]]*\]", " " * 14, s).replace("**", ""))
    out, buf = [], []
    for line in [*txt.split("\n"), ""]:
        if line.startswith("|"):
            buf.append(line)
            continue
        if len(buf) > 2 and set(buf[1]) <= set("|-: "):
            rows = [[c.strip() for c in b.strip().strip("|").split("|")] for b in buf if b is not buf[1]]
            n = len(rows[0])
            if all(len(x) == n for x in rows):
                w = [min(56, max(7, wid(rows[0][j]) * .7, *(wid(x[j]) ** .85 for x in rows))) for j in range(n)]
                buf[1] = "|" + "|".join("-" * int(round(x)) for x in w) + "|"
        out += [*buf, line]
        buf = []
    return "\n".join(out[:-1])


def wilson(p, n, z=1.96):
    c, h = (p + z * z / 2 / n) / (1 + z * z / n), z * np.sqrt(p * (1 - p) / n + z * z / 4 / n / n) / (1 + z * z / n)
    return c - h, c + h


def newcombe(p1, p2, n):
    """独立な2割合の差 p1−p2 の95%区間(Newcombe)。"""
    (l1, u1), (l2, u2) = wilson(p1, n), wilson(p2, n)
    d = p1 - p2
    return d, d - np.hypot(p1 - l1, u2 - p2), d + np.hypot(u1 - p1, p2 - l2)


def judge() -> dict[str, dict]:
    """固定した基準による機械的判定。"""
    out = {}
    add = lambda k, v, e, **d: out.__setitem__(k, {"verdict": v, "evidence": e, **d})
    three = lambda ok, bad: "支持" if ok else "支持されない" if bad else "部分的に支持"

    r = T("104", "risk").set_index(["structure", "N"])
    p1, n = r.loc[("S7", 1), "p_loss"], int(r.n.iloc[0])
    d = {s: newcombe(p1, r.loc[(s, 32), "p_loss"], n) for s in ("S0", "S3", "S7", "S8")}
    ok = [s for s, x in d.items() if x[1] > 0]
    add("H1", three(bool(ok), not ok), f"D12で P(最悪Φ<0.5) は N=1 で {p1:.3f}、N=32 で " + "、".join(f"{s} {r.loc[(s, 32), 'p_loss']:.3f}" for s in d) + f"。差の95%区間が正の構造: {', '.join(ok) or 'なし'}(EXP-104)")

    x = J("102")["share_excess16_over5pct"]
    add("H2", three(x >= .95, x < .5), f"最適数の16倍で必要労働が5%以上増える標本は {pct(x)}(EXP-102, {len(T('102', 'lhs'))}標本)")

    g, c = T("105", "grid"), T("105", "connect_effect")
    need = flow_need()
    ex = g[(g.autonomy_1y >= .9) & (g.transport_budget >= need)]
    q = c[(c.scenario == "D12") & (c.capital_budget == 1.3)].sort_values("self_share")
    inter = q.lo.iloc[0] > q.hi.iloc[-1]
    add("H3", three(len(ex) > 0 and inter, len(ex) == 0), f"A≥0.9かつ輸送予算≥{need:.2f}(統合型の平常時必要量)の設計が {len(ex)} 点ある。輸送予算の効果(D12)は s=0 で {q.effect.iloc[0]:.2f}、s=1 で {q.effect.iloc[-1]:.2f}(EXP-105)")

    o, k = T("102", "one_factor"), T("113", "scores").drop_duplicates(["factor", "value"])
    base = o[o.factor == "基準"].N_opt.tolist()
    ratio = lambda v: max(v) / min(v)
    f = {"輸送コスト": ratio(base + o[o.factor.isin(["輸送費用"])].N_opt.tolist()),
         "エネルギー価格": max(ratio(base + o[o.factor == n0].N_opt.tolist()) for n0 in o.factor.unique() if "エネルギー" in n0),
         "自動化率": ratio(base + o[o.factor == "自動化率"].N_opt.tolist()),
         "資源分布": ratio(k[k.factor.str.startswith("資源")].N_opt.tolist()), "障害発生条件": ratio(k[k.factor == "障害率"].N_opt.tolist())}
    yes = [a for a, b in f.items() if b >= 1.5]
    add("H4", three(len(yes) == 5, not yes), "最適分割数の最大/最小比: " + "、".join(f"{a} {b:.2f}" for a, b in f.items()) + "(EXP-102, 113)", ratios=f)

    p = T("103", "paired").set_index(["metric", "scenario", "versus"])
    both = lambda m, s: bool((p.loc[[(m, s, "S0"), (m, s, "S8")], "lo"] > 0).all())
    win = [s for s in ("D3", "D8", "D12", "D13") if both("worst", s)]
    every = {m: [s for s in SCENARIOS if both(m, s)] for m in ("worst", "worst_exp", "worst_ess")}
    add("H5", three(bool(win), not win), "指定した4条件のうちS7がS0とS8の両方を有意に上回るもの: " + (", ".join(win) or "なし") + "。" + "、".join(f"{s}: 対S0 {p.loc[('worst', s, 'S0'), 'diff']:+.3f}, 対S8 {p.loc[('worst', s, 'S8'), 'diff']:+.3f}" for s in ("D3", "D8", "D12", "D13")) + "(EXP-103)",
        any_scenario=every)

    w, s = T("107", "network"), J("107")
    kb = w.capital_budget.max()
    ec = th.eta_critical(kb - 1, s["delta"], s["rho"])
    low = w[(w.capital_budget == kb) & (w.eta < ec)].phi_100y
    add("H6", three(low.max() < .5, low.min() >= .5), f"設備予算{kb:g}(最大)でも、更新能力が閾値 η_c={ec:.3f} 未満では100年後のΦの最大値が {low.max():.3f}(EXP-107)")

    v = J("110")
    x = v["share_L_below_42y"]["1"]
    add("H7", three(x >= .95, x < .5), f"人口100万人で全機能の L*<42年 となる標本は {pct(x)}、1,000万人で {pct(v['share_L_below_42y']['10'])}(EXP-110)")
    x = v["share_ratio_outside_half_double"]
    add("H8", three(x >= .95, x < .5), f"初期人口が定常の最小人口の0.5〜2倍の外にある標本は {pct(x, 1)}(EXP-110)")
    return out


def flow_need() -> float:
    """統合型(S0, N=32)の平常時の輸送量を、輸送予算1に対する比で表す。"""
    s = T("103", "summary").set_index(["structure", "scenario"])
    p, e = config.multicell(), load_layers()
    Y = e.steady(p["capital_budget"]) * p["total_population"] / 52
    return float(s.loc[("S0", "D0"), "flow_km"] / ((Y * TRADED).sum() * .52 * np.sqrt(p["total_population"] * 1e6 / p["density"])))


def irs_closed_form() -> float:
    """命題2系: 規模の経済が尽きない場合の最適供給圏の解析解と格子探索(EXP-101)の最大相対差。"""
    p, eco, t = config.multicell(), load_economy(), T("101", "threshold").query("scenario=='S1'").set_index("function").threshold_m
    err = []
    for r in T("101", "persistent_irs").itertuples():
        i = SECTORS.index(r.function)
        tau, v, a = eco.A[TRANS, i] * eco.lab[TRANS], eco.lab[i], r.exponent
        C = (2 * (1 - a) * v * t[r.function] ** (1 - a) * p["haul_ref"] * np.sqrt(p["density"] / 1e6) / (tau * p["haul_geometry"])) ** (1 / (1.5 - a))
        err.append(abs(r.catchment_m / C - 1))
    assert len(TR) and RND
    return max(err)


def values(jd) -> dict[str, str]:
    v: dict[str, str] = {}
    e, par, tab = load_layers(), config.multicell(), config.multicell_table()
    v |= {f"p_{k}": sig(x) for k, x in par.items()}
    v |= {"p_count": str(len(tab)), "p_count_C": str(sum(x["ev"] == "C" for x in tab.values())), "p_count_D": str(sum(x["ev"] == "D" for x in tab.values()))}
    v |= {"delta": f"{e.delta:.3f}", "n_layers": str(len(LAYERS)), "serv_share": pct((e.c / e.c.sum())[-1]), "mineral_share": pct((e.c / e.c.sum())[LAYERS.index("MINERAL")], 1), "side": sig(np.sqrt(par["total_population"] * 1e6 / par["density"]))}
    # EXP-101
    u, o, t = (T("101", k).query("scenario=='S1'") for k in ("uniform", "optimal", "threshold"))
    for P, g in u.groupby("population_m"):
        b = g.loc[g.labour.idxmin()]
        v |= {f"u_N_{P:g}": f"{b.N:g}", f"u_c_{P:g}": f"{b.labour:.3f}", f"u_c1_{P:g}": f"{g[g.N == 1].labour.iloc[0]:.3f}", f"u_c1024_{P:g}": f"{g[g.N == 1024].labour.iloc[0]:.2f}", f"u_catch_{P:g}": sig(P / b.N, 3)}
    r = o[o.population_m == 1000].iloc[0]
    v |= {f"catch_{k}": sig(r[f"catch_{k}"]) for k in FJ} | {"opt_c_1000": f"{r.labour:.3f}", "opt_gain": pct(u[(u.population_m == 1000)].labour.min() / r.labour - 1, 1), "catch_ratio": sig(max(r[f"catch_{k}"] for k in FJ) / min(r[f"catch_{k}"] for k in FJ), 2)}
    th0 = t.set_index("function").threshold_m
    v |= {f"thr_{k}": sig(x) for k, x in th0.items()}
    ir = T("101", "persistent_irs")
    v |= {"irs_err": pct(irs_closed_form(), 1), "irs_min": sig(ir[ir.exponent == .7].catchment_m.min(), 2), "irs_max": sig(ir[ir.exponent == .7].catchment_m.max(), 2)}
    v["table_catchment"] = md(["機能", "閾値人口 $P_s$ [百万人]", "最適供給圏(100百万人)", "(1,000百万人)", "(8,000百万人)", "規模の経済が尽きない場合($a=0.7$)"],
        [[FJ[k], sig(th0[k]), *[sig(float(o[o.population_m == P][f"catch_{k}"].iloc[0])) for P in (100, 1000, 8000)], sig(ir[(ir.exponent == .7) & (ir.function == k) & (ir.population_m == 1000)].catchment_m.iloc[0]) if k != "RND" else "―"] for k in FJ])
    # EXP-102, 113
    s, one = J("102"), T("102", "one_factor")
    v |= {f"rc_{k}": f"{x:+.2f}" for k, x in s["rank_corr_catchment"].items()} | dict(zip(("c5", "c50", "c95"), (sig(x, 3) for x in s["catchment_q05_50_95"]), strict=True))
    v |= {"ex16": pct(s["share_excess16_over5pct"]), "int5": pct(s["share_integrated_worse5"]), "n102": str(len(T("102", "lhs")))}
    v["table_onefactor"] = md(["条件", "値(低→高)", "最適な一律分割数"], [[f, " / ".join(f"{x:g}" if not isinstance(x, str) else x for x in g.value), " / ".join(f"{x:g}" for x in g.N_opt)] for f, g in one.assign(value=one.value.map(lambda x: float(x) if str(x).replace(".", "").isdigit() else x)).groupby("factor", sort=False)])
    k = T("113", "scores").drop_duplicates(["factor", "value"])
    v["table_exp113"] = md(["条件", "値", "最適な細胞数", "95%区間"], [[r.factor, f"{r.value:g}", r.N_opt, f"{r.N_opt_lo}–{r.N_opt_hi}"] for r in k.itertuples()])
    v |= {f"h4_{i}": f"{x:.2f}" for i, x in enumerate(jd["H4"]["ratios"].values())}
    # EXP-103
    m, p = T("103", "summary").set_index(["structure", "scenario"]), T("103", "paired").set_index(["metric", "scenario", "versus"])
    v |= {f"w_{a}_{b}": f"{x:.3f}" for (a, b), x in m.worst.items()} | {f"wx_{a}_{b}": f"{x:.2f}" for (a, b), x in m.worst_exp.items()} | {f"we_{a}_{b}": f"{x:.2f}" for (a, b), x in m.worst_ess.items()}
    v |= {f"rec_{a}_{b}": f"{x:.0f}" for (a, b), x in m.recovery.items()} | {f"stop_{a}_{b}": pct(x) for (a, b), x in m.stopped_pop.items()}
    v |= {f"d_{b}_{c}": f"{r['diff']:+.3f}(95%区間 {r.lo:+.3f}〜{r.hi:+.3f})" for (a, b, c), r in p.iterrows() if a == "worst"}
    an = jd["H5"]["any_scenario"]
    v |= {"h5_any": "、".join(an["worst"]) or "なし", "h5_any_exp": "、".join(an["worst_exp"]) or "なし", "h5_any_ess": "、".join(an["worst_ess"]) or "なし"}
    cv = T("103", "convergence")
    v |= {f"se_{a}_{b}": f"{cv[(cv.structure == a) & (cv.scenario == b) & (cv.seeds == 48)].se.iloc[0]:.4f}" for a in ("S0", "S7", "S8") for b in ("D3", "D12", "D13")}
    st = T("103", "structures").set_index("structure")
    v["table_structures"] = md(["構造", "辺の数", "平均次数", "$\\lambda_2$", "モジュール性", "平均リンク長 [km]", "独立経路数", "1年自律性"],
        [[f"{a} {STRUCTURES[a]}", f"{r.edges:.0f}", f"{r.mean_degree:.1f}", f"{r.algebraic_connectivity:.2f}", f"{r.modularity:.2f}", f"{r.c_mean_link_km:.0f}", f"{r.edge_disjoint:.1f}", f"{r.autonomy_1y:.2f}"] for a, r in st.iterrows()])
    o3 = ["S0", "S1", "S3", "S7", "S9", "S8", "S8b"]
    v["table_weights"] = md(["障害", "重み", *o3], [[c, n, *[f"{m.loc[(a, c), col]:.2f}" for a in o3]] for c in ("D3", "D12", "D13") for n, col in (("層の等加重", "worst"), ("支出加重", "worst_exp"), ("必需加重", "worst_ess"))])
    v["table_ndim"] = md(["構造", "平均Φ", "最小の層", "幾何平均", "必需を満たす人口", "停止人口の最大", "復旧 [週]"], [[a, *[f"{m.loc[(a, 'D13'), c]:.2f}" for c in ("mean", "min_k", "geo", "ess", "stopped_pop")], f"{m.loc[(a, 'D13'), 'recovery']:.0f}"] for a in o3])
    v |= {"auto_s0": f"{st.loc['S0', 'autonomy_1y']:.2f}", "auto_s7": f"{st.loc['S7', 'autonomy_1y']:.2f}", "auto_s8": f"{st.loc['S8', 'autonomy_1y']:.2f}"}
    # EXP-104
    r = T("104", "risk").set_index(["structure", "N"])
    v |= {f"risk_{a}_{b}": f"{x:.3f}" for (a, b), x in r.p_loss.items()} | {f"rs_{a}_{b}": f"{x:.3f}" for (a, b), x in r.worst_sd.items()}
    g = T("104", "by_N").set_index(["structure", "scenario", "N"])
    v |= {f"n_{a}_{b}_{c}": f"{x:.2f}" for (a, b, c), x in g.worst.items()} | {f"dup_{a}_{c}": f"{x:.2f}" for (a, b, c), x in g.duplication.items() if b == "D0"} | {f"pre_{a}_{c}": f"{x:.2f}" for (a, b, c), x in g.pre.items() if b == "D0"}
    # EXP-105
    g, c = T("105", "grid").query("capital_budget==1.3"), T("105", "connect_effect").query("capital_budget==1.3")
    best = {k: g.loc[g[f"worst_{k}"].idxmax()] for k in ("D3", "D12", "D13")}
    v |= {f"best_s_{k}": f"{x.self_share:.2f}" for k, x in best.items()} | {f"best_b_{k}": f"{x.transport_budget:.2g}" for k, x in best.items()} | {f"best_w_{k}": f"{x[f'worst_{k}']:.2f}" for k, x in best.items()}
    v |= {f"ce_{r.scenario}_{r.self_share:g}": f"{r.effect:.2f}" for r in c.itertuples()}
    v |= {"flow_need": f"{flow_need():.2f}", "n_high": str(int(((g.autonomy_1y >= .9) & (g.transport_budget >= flow_need())).sum())), "n_grid": str(len(g))}
    # EXP-106
    a, un = T("106", "central"), T("106", "uncertainty")
    hz = [h for h in dict.fromkeys(a.horizon) if h not in ("1日", "1週")]
    q = a[(a.N == 32) & (a.self_share == .5)].pivot(index="function", columns="horizon", values="A")
    un = un.set_index(["function", "horizon"])
    v["table_autonomy"] = md(["機能", *hz], [[f, *[f"{un.loc[(f, h), 'p50']:.2f} ({un.loc[(f, h), 'p5']:.2f}–{un.loc[(f, h), 'p95']:.2f})" if h in ("1年", "10年", "100年", "1000年") else f"{un.loc[(f, h), 'p50']:.2f}" for h in hz]] for f in q.index])
    v |= {f"a1_{f}": f"{q.loc[f, '1年']:.2f}" for f in q.index} | {f"a10_{f}": f"{q.loc[f, '10年']:.2f}" for f in q.index}
    # EXP-107
    s, w, rc = J("107"), T("107", "network"), T("107", "recovery").groupby("capital_budget").mean()
    v |= {f"etac_{k.replace('.', '')}": f"{x:.3f}" for k, x in s["eta_c"].items()} | {"rho": f"{s['rho']:g}", "err107": f"{s['max_error_away_from_critical']:.4f}"}
    for kb, x in w[w.structure == "S7"].groupby("capital_budget"):
        x, n0 = x.sort_values("eta"), f"{kb * 10:.0f}"
        i = int(np.argmax((x.phi_100y >= .5).to_numpy()))
        v |= {f"eta8_{n0}": f"{x.eta.iloc[i - 1]:.3g}〜{x.eta.iloc[i]:.3g}", f"jump_{n0}": f"{x.phi_100y.iloc[i - 1]:.2f}から{x.phi_100y.iloc[i]:.2f}"}
    v["table_recovery"] = md(["設備予算", "復旧した割合", "復旧までの週数", "最悪時Φ"], [[f"{k:g}", pct(r.recovered), f"{r.recovery:.0f}" if r.recovered == 1 else "期間内に全例は復旧せず", f"{r.worst:.2f}"] for k, r in rc.iterrows()])
    # EXP-108
    s, sl = J("108"), T("108", "slopes")
    v |= {"er_c": f"{s['er_crossing_f']:.2f}", "er_t": f"{s['er_theory_f']:.2f}"} | {f"sl_{r.kind}_{r.N}": f"{r.max_slope:.1f}" for r in sl[sl.quantity == "機能維持率"].itertuples()}
    f8 = T("108", "function").query("structure=='S7' and N==32")
    v |= {f"tau_{str(t).replace('.', '')}": f"{f8[(f8.tau == t) & np.isclose(f8.f, .4)].phi.iloc[0]:.2f}" for t in (.005, .02, .1)}
    # EXP-109
    wn, pr = T("109", "winners"), T("109", "prcc").set_index(["output", "parameter"]).prcc
    v["table_winners"] = md(["障害", "重み", "S0が最良", "S7が最良", "S8が最良", "差0.01以内"], [[r.scenario, r.weight, pct(r.best_S0), pct(r.best_S7), pct(r.best_S8), pct(1 - r.best_S0 - r.best_S7 - r.best_S8)] for r in wn.itertuples()])
    v |= {f"pr_{a}_{b}": f"{x:+.2f}" for (a, b), x in pr.items()}
    v |= {"n109": str(J("109")["n"])} | {f"win_{r.scenario}_{s}": pct(getattr(r, f"best_{s}")) for r in wn[wn.weight == "層の等加重"].itertuples() for s in ("S0", "S7", "S8")}
    # EXP-110
    s, gr = J("110"), T("110", "growth")
    v |= {f"st_{k}": f"{x:.1f}" for k, x in s["steady_min_m"].items()} | {f"L42_{k.replace('.', '')}": pct(x) for k, x in s["share_L_below_42y"].items()} | dict(zip(("P0_5", "P0_50", "P0_95"), (sig(x * 100, 2) for x in s["P0_q"]), strict=True)) | dict(zip(("ms_5", "ms_50", "ms_95"), (f"{x:.2f}" for x in s["mass_q"]), strict=True))
    v |= {"P0_out": pct(s["share_ratio_outside_half_double"], 1), "floor": pct(s["share_floor_binds"])}
    G = lambda q0, a0: float(gr[np.isclose(gr.q, q0) & np.isclose(gr.automation, a0)].g.iloc[0])
    v |= {"g_7_0": f"{G(.7, 0):.3f}", "g_7_6": f"{G(.7, .6):.3f}", "g_10_0": f"{G(1, 0):.3f}", "g_2_0": f"{G(.2, 0):.3f}"}
    L = T("110", "critical_delay")
    L = L[(L.holding == .05)]
    v["table_delay"] = md(["資源", *[f"{P * 100:,g}万人" if P < 100 else "1億人" for P in (.001, .01, .1, 1, 10, 100)]], [[LAYER_JA[LAYERS.index(k)], *[f"{x:.0f}" for x in L[L.layer == k].sort_values("population_m").L_star]] for k in LAYERS if k in set(L.layer)])
    M = T("110", "seed_mass")
    v["table_seed"] = md(["組立比率 $\\psi$", "完成時まで", "完成後100年を含む", "完成後1,000年を含む"], [[f"{ps:g}", *[sig(M[(M.psi == ps) & (M["T"] == 50) & np.isclose(M.g, .2) & (M.horizon == H)].mass.iloc[0]) for H in (0, 100, 1000)]] for ps in (.5, .8, .9, .95, .99, 1.0)])
    v |= {"seed_09_100": sig(M[(M.psi == .9) & (M["T"] == 50) & np.isclose(M.g, .2) & (M.horizon == 100)].mass.iloc[0], 2), "cell_pop": sig(J("106")["population_m_at_N32"])}
    # EXP-111
    s, d = J("111"), T("111", "designs")
    v |= {"n111": f"{s['n']:,}", "f111": str(s["feasible"]), "p111": str(s["pareto"])}
    pf = d[d.pareto].sort_values("cost")
    v["table_pareto"] = md(["番号", "構造", "細胞数", "域内生産比率", "輸送予算", "備蓄倍率", "設備予算", "費用指数", "障害時Φ", "1年自律性"], [[i + 1, r.structure, r.N, f"{r.self_share:.2f}", f"{r.transport_budget:.2f}", f"{r.reserve_scale:.1f}", f"{r.capital_budget:.2f}", f"{r.cost:.2f}", f"{r.robust:.2f}", f"{r.autonomy_1y:.2f}"] for i, r in enumerate(pf.itertuples())])
    v |= {"p_struct": "、".join(sorted(set(pf.structure))), "p_nmin": str(pf.N.min()), "p_nmax": str(pf.N.max())}
    s = J("112")
    v |= {"chk_mvc": f"{s['N=1でMVC-R1と一致']:.0e}", "chk_int": f"{s['整数条件の緩和']:.0e}", "chk_mass": f"{s['質量収支']:.0e}"}
    # 判定
    hy = yaml.safe_load((CONFIGS / "hypotheses_001.yaml").read_text(encoding="utf-8"))
    v |= {k: x["verdict"] for k, x in jd.items()} | {f"ev_{k}": x["evidence"] for k, x in jd.items()}
    v["table_hyp"] = md(["仮説", "内容", "支持の条件", "棄却の条件"], [[k, h["text"], h["support"], h["reject"]] for k, h in hy.items()])
    v["table_judge"] = md(["仮説", "判定", "根拠"], [[k, f"**{x['verdict']}**", x["evidence"]] for k, x in jd.items()])
    v["table_hypfull"] = "\n".join(f"**{k}** {h['text']}\n\n- 対立仮説: {h['alt']}\n- 帰無仮説: {h[None]}\n- 検証方法: {h['method']}\n- 必要データ: {h['data']}\n" for k, h in hy.items())
    v["table_scenarios"] = md(["記号", "内容"], [[k, x] for k, x in SCENARIOS.items()])
    esc = lambda x: str(x).replace("$", "\\$").replace("|", "/")
    v["table_params"] = md(["パラメータ", "中心値", "範囲", "単位", "根拠", "Level", "備考"], [[x["name"], x["value"], f"{x['low']}–{x['high']}", x["unit"], x["ev"], x["level"], esc(x["note"]) or "―"] for x in tab.values()])
    lay = config.multicell_layers()
    v["table_layers"] = md(["層", "備蓄 [週]", "損失 [/1,000km]", "閾値人口 [百万人]", "資源をもつ細胞の割合", "最終消費の構成比"], [[LAYER_JA[i], lay["reserve_weeks"][i], lay["loss_per_1000km"][i], sig(e.threshold[i]) + ("(仮定)" if lay["threshold_pop_assumed"][i] is not None else "(算出)"), lay["endowment"][i], pct((e.c / e.c.sum())[i], 1)] for i in range(len(LAYERS))])
    ex = []
    for i in range(101, 114):
        r = json.loads((RESULTS / f"EXP-{i}" / "run.json").read_text(encoding="utf-8"))
        ex.append([f"EXP-{i}", r["title"], r["data_class"], "、".join(f"{a}={esc(b)}" for a, b in r["settings"].items() if a != "N") or "―"])
    v["table_experiments"] = md(["ID", "内容", "データ種別", "主な設定"], ex)
    return {k: str(x) for k, x in v.items()}


HDR = r"""\usepackage{caption}\captionsetup[table]{labelformat=empty}\captionsetup{font=small}
\usepackage{etoolbox}\AtBeginEnvironment{longtable}{\footnotesize}
\setkeys{Gin}{width=0.94\linewidth,height=0.45\textheight,keepaspectratio}
\AtBeginDocument{\renewcommand{\figurename}{図}\renewcommand{\contentsname}{目次}}
\usepackage{float}\floatplacement{figure}{H}
\emergencystretch=3em
\usepackage{needspace}\AtBeginEnvironment{longtable}{\needspace{7\baselineskip}}
"""
TITLE = "多細胞型文明における自律性と接続性の統合理論"
SUB = "生物学的組織構造に着想を得た分散型高度技術文明の数理モデルと恒星間拡張可能性"
CITE = r"\[(@[LD]\d{3}(?:; @[LD]\d{3})*)\]"


def main():
    jd = judge()
    (PAPER / "results").mkdir(parents=True, exist_ok=True)
    (PAPER / "results/judgement.json").write_text(json.dumps(jd, ensure_ascii=False, indent=1), encoding="utf-8")
    v = values(jd)
    sub = lambda s: re.sub(r"\{\{([\w.]+)\}\}", lambda m: v[m[1]], s)
    txt = "\n\n".join(p.read_text(encoding="utf-8").strip() for p in sorted((PAPER / "sections").glob("*.md")))
    en, lim = ((PAPER / f).read_text(encoding="utf-8") for f in ("abstract_en.tmpl.md", "sections/14_discussion.md"))
    claims = [(k, a) for k, a in re.findall(r"<!-- *(H\d)=(\S+?) *-->", txt + en)]      # 文章の定性的な主張と判定の照合
    wrong = [f"{k}: 本文「{a}」 判定「{jd[k]['verdict']}」" for k, a in claims if jd[k]["verdict"] != a]
    missing = sorted(set(re.findall(r"\{\{([\w.]+)\}\}", txt + en)) - set(v))
    if missing or wrong or len({k for k, _ in claims}) < 8:
        sys.exit(f"未定義の値: {missing}\n判定と合わない主張: {wrong}\n照合した主張: {sorted({k for k, _ in claims})}")
    txt = sub(re.sub(r"\n?<!--.*?-->", "", txt))
    order = {int(f): i + 1 for i, f in enumerate(re.findall(r"\(figures/fig(\d+)_", txt))}
    refs = {int(x) for x in re.findall(r"図(\d+)", txt)}
    if refs - set(order):
        sys.exit(f"図が存在しない参照: {refs - set(order)}")
    txt = re.sub(r"図(\d+)", lambda m: f"図{order[int(m[1])]}", txt)
    for f in re.findall(r"\((figures/[^)]+)\)", txt):
        assert (PAPER / f).exists(), f
    cat = {r["id"]: r for r in csv.DictReader((ROOT / "literature/catalog.csv").open(encoding="utf-8"))}
    dat = {"D001": "World Input-Output Database 2016 Release. DataverseNL. https://doi.org/10.34894/PJ2M1C", "D004": "World Input-Output Database 2013 Release (Environmental Accounts). DataverseNL. https://doi.org/10.34894/XDTAUZ", "D010": "World Bank, World Development Indicators. https://api.worldbank.org/v2/"}
    cited = sorted(set(re.findall(r"@([LD]\d{3})", txt)))
    # 書誌だけを確認した文献の引用に † を付ける(手で付けない)
    txt = re.sub(CITE, lambda m: m[0] + ("†" if any(k in cat and cat[k]["verification"] == "metadata_only" for k in re.findall(r"[LD]\d{3}", m[1])) else ""), txt)
    n = {k: sum(cat[c]["verification"].startswith(k) for c in cited if c in cat) for k in ("fulltext", "abstract", "metadata")}
    txt = txt.replace("[[n_cited]]", str(sum(n.values()))).replace("[[n_full]]", str(n["fulltext"])).replace("[[n_abs]]", str(n["abstract"])).replace("[[n_meta]]", str(n["metadata"])).replace("[[n_catalog]]", str(len(cat)))
    (PAPER / "results/values.json").write_text(json.dumps(v, ensure_ascii=False, indent=1), encoding="utf-8")
    m_ = re.sub(r"!\[([^\]]+)\]\(figures/fig(\d+)_", lambda m: f"![図{order[int(m[2])]} {m[1]}](figures/fig{m[2]}_", txt)
    m_ = re.sub(r"^(!\[(図[^\]]+)\]\([^)]+\))$", r"\1\n\n*\2*", m_, flags=re.M).replace(" {-}", "")
    m_ = re.sub(CITE, lambda m: "[" + m[1].replace("@", "") + "]", m_)
    lab = {"fulltext_partial": "本文の一部を確認", "abstract_read": "抄録確認", "metadata_only": "書誌のみ確認"}
    lst = "\n".join(f"- **[{k}]** " + (f"{cat[k]['authors']} ({cat[k]['year']}). {cat[k]['title']}. *{cat[k]['container']}*. {cat[k]['url']}({lab[cat[k]['verification']]})" if k in cat else dat[k]) for k in cited)
    c, s, out, app = 0, 0, [], False
    for line in m_.splitlines():
        if line.startswith("# "):
            app = line in ("# 要旨", "# 付録")
            if not app:
                c, s = c + 1, 0
                line = f"# 第{c}章 {line[2:]}"
        elif line.startswith("## ") and not app:
            s += 1
            line = f"## {c}.{s} {line[3:]}"
        out.append(line)
    head = "<!-- 自動生成: scripts/build_paper_001.py。編集は sections/ で行うこと -->\n\n"
    (PAPER / "paper_ja.md").write_text(head + f"# {TITLE}\n\n**― {SUB} ―**\n\n作業稿 0.1(査読前)\n\n" + "\n".join(out) + f"\n\n# 参考文献\n\n{lst}\n", encoding="utf-8")
    (PAPER / "abstract_en.md").write_text("<!-- 自動生成: abstract_en.tmpl.md を編集すること -->\n\n" + re.sub(r"\n?<!--.*?-->", "", sub(en)), encoding="utf-8")
    body = sub(re.sub(r"\n?<!--.*?-->", "", lim))
    a, b = body.index("## 限界"), body.index("## ", body.index("## 限界") + 5)
    (PAPER / "limitations.md").write_text(head.replace("sections/", "sections/14_discussion.md") + "# 第001論文の限界\n\n" + re.sub(CITE, lambda m: "[" + m[1].replace("@", "") + "]", body[a + len("## 限界"):b].strip()) + "\n", encoding="utf-8")
    for d in ("tables", "appendix"):
        (PAPER / d).mkdir(exist_ok=True)
    for k in (k for k in v if k.startswith("table_")):
        d = "appendix" if k in ("table_params", "table_layers", "table_experiments", "table_hypfull", "table_scenarios") else "tables"
        (PAPER / d / f"{k}.md").write_text(head + v[k] + "\n", encoding="utf-8")
    src, hdr = PAPER / "results/_build.md", PAPER / "results/_header.tex"
    src.write_text(fit_columns(txt.replace(".svg)", ".pdf)")) + "\n\n# 参考文献 {-}\n\n†は書誌情報だけを確認した文献を示す。\n\n::: {#refs}\n:::\n", encoding="utf-8")
    hdr.write_text(HDR, encoding="utf-8")
    subprocess.run(["pandoc", str(src), "-f", "markdown", "-s", "-o", str(PAPER / "paper_ja.tex"), "--citeproc", "--bibliography", str(PAPER / "references.bib"), "--number-sections", "--toc", "--toc-depth=2", "-H", str(hdr),
                    "-V", "documentclass=ltjsarticle", "-V", "classoption=a4paper", "-V", "luatexjapresetoptions=haranoaji", "-V", "colorlinks=true", "-V", "geometry:margin=25mm", "-M", f"title={TITLE}", "-M", f"subtitle={SUB}",
                    "-M", "date=作業稿 0.1(査読前) 2026年12月31日", "-M", "link-citations=true"], check=True)
    src.unlink()
    hdr.unlink()
    print("figures:", len(order), "citations:", len(cited), n, "values:", len(v), "chars:", len(txt))
    for k, x in jd.items():
        print(k, x["verdict"], "|", x["evidence"])
    if "--no-pdf" in sys.argv or not shutil.which("lualatex"):
        print("PDF は生成していない")
        return
    r = subprocess.run(["latexmk", "-lualatex", "-interaction=nonstopmode", "-halt-on-error", "paper_ja.tex"], cwd=PAPER, capture_output=True)
    log = (PAPER / "paper_ja.log").read_text(encoding="utf-8", errors="replace")
    bad = [x for x in log.splitlines() if x.startswith("!") or "Missing character" in x or "undefined" in x]
    wide = [float(x) for x in re.findall(r"Overfull \\hbox \(([\d.]+)pt", log)]
    print("latexmk exit", r.returncode, "| 問題行:", len(bad), *sorted(set(bad))[:15], f"| 10ptを超えるはみ出し: {sum(x > 10 for x in wide)}(最大 {max(wide, default=0):.0f}pt)", sep="\n  ")
    subprocess.run(["latexmk", "-c", "paper_ja.tex"], cwd=PAPER, capture_output=True)
    sys.exit(r.returncode)


if __name__ == "__main__":
    main()
