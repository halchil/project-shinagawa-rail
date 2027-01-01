"""results/ の CSV から論文の図を生成する。  使い方: uv run python scripts/make_figures.py [fig番号 ...]"""
import csv
import json
import sys

import networkx as nx
import numpy as np
import pandas as pd

from shinagawa_rail.models.input_output import coefficients
from shinagawa_rail.paths import PROCESSED, RESULTS, ROOT
from shinagawa_rail.visualization.style import (
    AQUA,
    BLUE,
    CAT,
    INK,
    INK2,
    NEUTRAL,
    ORANGE,
    SEQ,
    VIOLET,
    finish,
    plt,
)

R = lambda e, t: pd.read_csv(RESULTS / e / f"{t}.csv")


def plain_log(ax, axis="y"):
    """対数軸を 1, 2, 5, 10 … の通常表記にする。"""
    from matplotlib.ticker import FuncFormatter, LogLocator, NullFormatter
    a = getattr(ax, f"{axis}axis")
    a.set_major_locator(LogLocator(base=10, subs=(1, 2, 5)))
    a.set_major_formatter(FuncFormatter(lambda v, _: f"{v:g}"))
    a.set_minor_formatter(NullFormatter())


PAR = {k: v for k, v in dict(employment_ratio="就業率 λ", scale_multiplier="最小規模倍率 κ", fixed_share="固定労働比率 σ",
       knowledge_staff="研究要員 N_K", reserve_margin="設備余裕率", energy_intensity="エネルギー原単位", electrification="電化係数",
       pv_capex="太陽光費用", storage_hours="蓄電時間", living_standard="生活水準 q", automation="自動化率 α",
       robot_capex="ロボット費用").items()}


def boxes(ax, nodes, edges, w=1.7, h=0.62, fs=8):
    for (x, y, t, c) in nodes.values():
        ax.add_patch(plt.matplotlib.patches.FancyBboxPatch((x - w / 2, y - h / 2), w, h, boxstyle="round,pad=0.02,rounding_size=0.08",
                                                           fc="white", ec=c, lw=1.6, zorder=3))
        ax.text(x, y, t, ha="center", va="center", fontsize=fs, zorder=4)
    for a, b, t, *o in edges:
        xa, ya, xb, yb = *nodes[a][:2], *nodes[b][:2]
        rad = o[0] if o else 0
        dx, dy = xb - xa, yb - ya
        s = min((w / 2 + .05) / abs(dx) if dx else 9, (h / 2 + .05) / abs(dy) if dy else 9)
        ax.annotate("", (xb - dx * s, yb - dy * s), (xa + dx * s, ya + dy * s), zorder=2,
                    arrowprops=dict(arrowstyle="-|>", color=INK2, lw=1.1, connectionstyle=f"arc3,rad={rad}"))
        if t:
            ax.text((xa + xb) / 2 + rad * dy * .5, (ya + yb) / 2 - rad * dx * .5, t, fontsize=fs - 1, color=INK2, ha="center", va="center", zorder=5,
                    bbox=dict(fc="white", ec="none", pad=0.8))
    ax.axis("off")
    ax.autoscale_view()


def f01():
    fig, ax = plt.subplots(figsize=(7.2, 4.6))
    n = {"en": (0, 4, "01 エネルギー", ORANGE), "mi": (2.4, 4, "02 鉱物\n10 資源循環", ORANGE), "wa": (4.8, 4, "09 水", ORANGE), "fo": (7.2, 4, "08 食料", ORANGE),
         "me": (0, 2.7, "03 金属  04 化学", BLUE), "ma": (2.4, 2.7, "05 機械工業", BLUE), "se": (4.8, 2.7, "06 半導体", BLUE), "co": (7.2, 2.7, "07 建築・土木", BLUE),
         "mt": (0, 1.4, "19 保守・更新", BLUE), "tr": (2.4, 1.4, "11 物流  12 通信", BLUE), "ai": (4.8, 1.4, "13 計算・AI", BLUE), "rd": (7.2, 1.4, "20 冗長性", BLUE),
         "ed": (0, .1, "15 教育・研究", VIOLET), "po": (2.4, .1, "16 人口・労働", VIOLET), "he": (4.8, .1, "14 医療  17 行政", VIOLET), "ec": (7.2, .1, "18 環境・生態系", AQUA)}
    e = [("en", "me", ""), ("mi", "me", ""), ("me", "ma", ""), ("ma", "se", ""), ("se", "ma", "", .35), ("ma", "tr", ""), ("se", "ai", ""), ("ma", "mt", ""),
         ("wa", "fo", ""), ("ma", "co", "", -.35), ("ed", "po", ""), ("po", "tr", ""), ("he", "po", ""), ("wa", "se", ""), ("mt", "me", "")]
    boxes(ax, n, e, w=1.95)
    ax.text(-1, 4.62, "橙: 資源・供給   青: 生産・基盤   紫: 人と制度   緑: 環境(主要な依存のみ表示)", fontsize=8, color=INK2)
    finish(fig, "fig01_system", "概念図")


def f02():
    c = R("EXP-003", "composition").query("kind=='power'")
    it = ["産業", "家計", "植物工場", "ロボット・AI", "低品位資源回収", "送電損失等"]
    s = R("EXP-003", "scenarios").set_index(["scenario", "q"]).P_m
    keys = [("S1", .7, "minP"), ("S2", 1., "minP"), ("S3", .7, "minP"), ("S7", 1., "minP"), ("S7", 1., "minA"), ("S8b", 1., "minP"), ("S8a", .7, "minP")]
    pa = R("EXP-003", "scenarios").set_index(["scenario", "q"]).P_at_minA
    fig, ax = plt.subplots(figsize=(7, 3.4))
    for i, (a, q, o) in enumerate(keys):
        d = c[(c.scenario == a) & (c.q == q) & (c.objective == o)].set_index("item").value
        left, P = 0, (s if o == "minP" else pa)[(a, q)]
        for k, col in zip(it, CAT, strict=False):
            v = d[k] / P
            ax.barh(i, v, left=left, color=col, height=.62, ec="white", lw=1.2, label=k if i == 0 else None)
            left += v
        ax.text(left + .1, i, f"{left:.1f}", va="center", fontsize=8)
    ax.set_yticks(range(len(keys)), [f"{a} (q={q}, {'人口' if o == 'minP' else '面積'}最小)" for a, q, o in keys])
    ax.invert_yaxis()
    ax.grid(axis="y", visible=False)
    ax.set_xlabel("一人当たり電力需要(年平均, 発電端) [kW/人]")
    ax.legend(ncol=3, loc="upper center", bbox_to_anchor=(.45, 1.2), fontsize=8)
    finish(fig, "fig02_energy", "モデル計算", "EXP-003")


def f03():
    fig, ax = plt.subplots(figsize=(7, 2.9))
    n = {"x": (0, 2, "域外流入\n(シナリオ依存)", INK2), "r": (0, .6, "域内採取\n(普通岩を含む)", ORANGE), "s": (2.7, 1.3, "備蓄 S", BLUE), "p": (5.2, 1.3, "生産・加工", BLUE),
         "u": (7.7, 1.3, "使用中ストック U", BLUE), "c": (5.2, -.2, "回収・選別", AQUA), "w": (7.7, -.2, "散逸 W", INK2)}
    boxes(ax, n, [("x", "s", ""), ("r", "s", ""), ("s", "p", "投入"), ("p", "u", ""), ("u", "c", "ρ o"), ("u", "w", "(1−ρ) o"), ("c", "s", "二次原料")], w=1.75)
    finish(fig, "fig03_material_cycle", "概念図")


def f04():
    fig, ax = plt.subplots(figsize=(7, 2.7))
    n = {"r": (0, 1.2, "降水・流出\n(外部: 許容)", AQUA), "i": (2.6, 1.2, "取水\n(流出の一部)", BLUE), "a": (5.2, 2, "灌漑", ORANGE), "u": (5.2, .4, "都市・工業用水", ORANGE),
         "t": (7.8, .4, "処理・再利用", BLUE), "o": (7.8, 2, "蒸発散・海域", AQUA)}
    boxes(ax, n, [("r", "i", ""), ("i", "a", ""), ("i", "u", ""), ("a", "o", ""), ("u", "t", ""), ("t", "u", "再利用", .45), ("t", "o", "")], w=1.75)
    finish(fig, "fig04_water_cycle", "概念図")


def f05():
    t = np.load(PROCESSED / "wiod2014_JPN.npz")
    k = t["x"] > 0
    A, codes, x = coefficients((t["Zd"] + t["Zm"])[np.ix_(k, k)], t["x"][k]), t["codes"][k], t["x"][k]
    g = nx.DiGraph()
    for i, j in zip(*np.nonzero(A >= .05), strict=True):
        if i != j:
            g.add_edge(codes[i], codes[j], weight=A[i, j])
    pos = nx.kamada_kawai_layout(g.to_undirected(), weight=None)
    fig, ax = plt.subplots(figsize=(7, 5))
    sz = dict(zip(codes, x, strict=True))
    man = lambda c: BLUE if c[0] == "C" else (ORANGE if c[0] in "ABDE" else NEUTRAL)
    nx.draw_networkx_edges(g, pos, ax=ax, edge_color="#b0b0b0", width=[.4 + 5 * d["weight"] for *_, d in g.edges(data=True)], arrowsize=7, node_size=300)
    nx.draw_networkx_nodes(g, pos, ax=ax, node_size=[60 + sz[c] / 1200 for c in g], node_color=[man(c) for c in g], edgecolors="white")
    nx.draw_networkx_labels(g, pos, ax=ax, font_size=6.5, font_family="BIZ UDGothic")
    ax.axis("off")
    ax.set_title("青: 製造業  橙: 一次産業・エネルギー・水  灰: サービス等\n矢印 i→j は投入係数 ≥ 0.05、円の大きさは産出額", fontsize=8.5, color=INK2)
    finish(fig, "fig05_industry_network", "実測データ", "WIOD 2016, 日本2014年 (D001)")


def f06():
    c = R("EXP-003", "composition").query("kind=='land'").copy()
    c["item"] = c["item"].replace({"核融合": "発電・採掘", "採掘": "発電・採掘", "太陽光": "発電・採掘", "工業": "都市・工業", "都市・道路": "都市・工業"})
    c = c.groupby(["scenario", "q", "objective", "item"]).value.sum()
    it = ["農地(露地)", "植物工場", "都市・工業", "発電・採掘", "自然環境(留保)", "集水のための余剰地"]
    col = dict(zip(it, [BLUE, ORANGE, AQUA, CAT[3], CAT[5], NEUTRAL], strict=True))
    s = R("EXP-003", "scenarios").set_index(["scenario", "q"])
    keys = [("S1", .7, "minP"), ("S4", .7, "minP"), ("S3", .7, "minP"), ("S7", 1., "minP"), ("S7", 1., "minA")]
    fig, ax = plt.subplots(figsize=(7, 3))
    for i, (a, q, o) in enumerate(keys):
        left, P = 0, s.loc[(a, q), "P_m" if o == "minP" else "P_at_minA"]
        for k in it:
            v = max(c[(a, q, o, k)], 0) / P * 1e3
            ax.barh(i, v, left=left, color=col[k], height=.62, ec="white", lw=1.2, label=k if i == 0 else None)
            left += v
        ax.text(left + 40, i, f"{left:,.0f}", va="center", fontsize=8)
    ax.set_yticks(range(len(keys)), [f"{a} (q={q}, {'人口' if o == 'minP' else '面積'}最小)" for a, q, o in keys])
    ax.invert_yaxis()
    ax.grid(axis="y", visible=False)
    ax.set_xlabel("一人当たり所要面積 [m²/人]")
    ax.legend(ncol=3, loc="upper center", bbox_to_anchor=(.45, 1.24), fontsize=8)
    finish(fig, "fig06_land_use", "モデル計算", "EXP-003")


def f07():
    d = R("EXP-005", "irrigation")
    fig, ax = plt.subplots(figsize=(6, 3.4))
    for (s, l), c in zip([("S1", "S1 現代技術 (q=0.7)"), ("S7", "S7 統合技術 (q=1)")], CAT, strict=False):
        z = d[d.scenario == s]
        ax.plot(z.irrigation_m, z.area_m2_pc, color=c, label=l)
        w = z[z.water_binding]
        ax.plot(w.irrigation_m, w.area_m2_pc, "o", color=c, ms=5)
    ax.axvline(.9, color=INK2, lw=1, ls=":")
    ax.text(.91, 700, "基準値(根拠区分C)", fontsize=8, color=INK2)
    ax.set(xlabel="農地面積当たりの取水 [m/年]", ylabel="一人当たり所要面積 [m²/人]", ylim=(0, None))
    ax.legend(title="●: 水が面積を決める範囲", fontsize=8, title_fontsize=8)
    finish(fig, "fig07_area_constraint", "モデル計算", "EXP-005")


def f08():
    d = R("EXP-005", "automation")
    fig, ax = plt.subplots(figsize=(6, 3.4))
    for q, c in zip((.7, 1., 1.2), CAT, strict=False):
        z = d[(d.q == q) & np.isfinite(d.P_m)]
        ax.plot(z.automation, z.P_m, color=c, label=f"q = {q}", marker="o", ms=4)
        if len(z) < 19:
            ax.axvline(z.automation.min(), color=c, lw=1, ls=":")
    ax.set(yscale="log", xlabel="自動化率 α(自動化可能労働のうち代替された割合)", ylabel="最小人口 [百万人]")
    ax.legend(title="生活水準(点線より左は実行不可能)", title_fontsize=8, fontsize=8)
    plain_log(ax)
    finish(fig, "fig08_automation", "モデル計算", "EXP-005, S1を基準")


def f09():
    d = R("EXP-005", "energy_area")
    fig, ax = plt.subplots(figsize=(6, 3.4))
    for k, c, l in (("dT=1K", BLUE, "許容昇温 1 K"), ("dT=0.3K", ORANGE, "許容昇温 0.3 K")):
        z = d[d.case == k]
        ax.plot(z.power_kw_pc, z.area_m2_pc, color=c, label=l, marker="o", ms=4)
        h = z[z.heat_binding]
        ax.plot(h.power_kw_pc, h.area_m2_pc, "s", color=c, ms=8, mfc="none")
    ax.set(xlabel="電力供給の上限 [kW/人]", ylabel="最小所要面積 [m²/人]", ylim=(0, None))
    ax.legend(title="□: 排熱制約が有効", title_fontsize=8, fontsize=8)
    finish(fig, "fig09_energy_area", "モデル計算", "EXP-005, S7, 人口1000万人に固定")


def f10():
    d = R("EXP-007", "depletion")
    fig, ax = plt.subplots(figsize=(6, 3.4))
    for y, c in zip((1, 10, 50, 100), [SEQ[1], SEQ[2], SEQ[4], SEQ[6]], strict=True):
        z = d[d.reserve_years == y]
        ax.plot(z.rho, z["T"], color=c)
        ax.text(.0, y * 1.12, f"備蓄 {y} 年分", fontsize=8, color=INK2)
    for h in (100, 1000):
        ax.axhline(h, color=INK2, lw=.8, ls=":")
    ax.set(yscale="log", xlabel="資源循環率 ρ", ylabel="備蓄枯渇までの年数 T [年]", ylim=(.8, 2e4))
    finish(fig, "fig10_recycling_lifetime", "モデル計算", "解析解 T=S₀/((1−ρ)m), EXP-007")


def f11():
    d = R("EXP-005", "kanto_region")
    fig, axs = plt.subplots(1, 3, figsize=(7.4, 3.1), sharey=True)
    from matplotlib.colors import BoundaryNorm, ListedColormap
    lev = [0, 2, 4, 8, 16, 32]
    cm = ListedColormap(SEQ[0:6:1][:5])
    for ax, (s, t) in zip(axs, [("S1", "S1 現代技術"), ("S3", "S3 核融合"), ("S7", "S7 統合技術")], strict=True):
        z = d[d.scenario == s].copy()
        z["v"] = np.where(np.isfinite(z.P_kanto_m), z.P_kanto_m, np.nan)
        m = z.pivot(index="q", columns="automation", values="v")
        im = ax.pcolormesh(m.columns, m.index, m.values, cmap=cm, norm=BoundaryNorm(lev, 5), ec="white", lw=.6)
        ax.set_facecolor("#ececec")
        ax.grid(False)
        ax.axhline(1, color=INK, lw=.8, ls=":")
        ax.set_title(t, fontsize=9)
        ax.set_xlabel("自動化率 α")
    axs[0].set_ylabel("生活水準 q(日本2014=1)")
    fig.colorbar(im, ax=axs, label="最小人口 [百万人]", shrink=.9)
    finish(fig, "fig11_feasible_region", "モデル計算", "EXP-005。面積32,424 km²以内。灰色は成立しない領域(中央値パラメータ)")


def f12():
    d = R("EXP-004", "area_energy").query("objective=='P'")
    fig, axs = plt.subplots(1, 2, figsize=(7.2, 3.2))
    for s, c in (("S7", BLUE), ("S8b", ORANGE)):
        z = d[d.scenario == s]
        axs[0].plot(z.A_kkm2, z.P_m, color=c, marker="o", ms=4, label=s)
        axs[1].plot(z.A_kkm2, z.E_gw, color=c, marker="o", ms=4, label=s)
    axs[0].set(xlabel="面積 [千 km²]", ylabel="最小人口 [百万人]", ylim=(0, None))
    axs[1].set(xlabel="面積 [千 km²]", ylabel="左の解での電力 [GW]", ylim=(0, None))
    axs[0].legend()
    finish(fig, "fig12_pareto", "モデル計算", "EXP-004, ε制約法, q=1")


def f13():
    d = R("EXP-004", "dependence_population")
    fig, ax = plt.subplots(figsize=(6, 3.4))
    for q, c in ((1., BLUE), (.7, ORANGE)):
        z = d[(d.q == q) & np.isfinite(d.P_m)]
        ax.plot(z.D * 100, z.P_m, color=c, marker="o", ms=4, label=f"q = {q}")
    ax.set(yscale="log", xlabel="貿易財の輸入依存率 [%]", ylabel="最小人口 [百万人]")
    first = d[(d.q == 1) & np.isfinite(d.P_m)].import_cap.min()
    ax.legend(title=f"q=1 は上限{first:.0%}未満の格子点で実行不可能", title_fontsize=8)
    plain_log(ax)
    finish(fig, "fig13_dependence", "モデル計算", "EXP-004, 現代技術")


def f14():
    d = R("EXP-010", "sobol")
    fig, axs = plt.subplots(1, 2, figsize=(7.4, 3.5))
    for ax, (s, t) in zip(axs, [("S1", "S1 現代技術"), ("S7", "S7 統合技術")], strict=True):
        z = d[d.scenario == s].sort_values("ST")
        y = np.arange(len(z))
        ax.barh(y, z.ST, xerr=z.ST_ci, color=BLUE, height=.6, error_kw=dict(ecolor=INK2, lw=1), label="総合指数 $S_T$")
        ax.plot(z.S1, y, "o", color=ORANGE, ms=5, label="一次指数 $S_1$")
        ax.set_yticks(y, [PAR[p] for p in z.parameter])
        ax.grid(axis="y", visible=False)
        ax.set(title=t, xlabel="分散への寄与", xlim=(-.05, 1.05))
    axs[1].legend(loc="lower right", fontsize=8)
    finish(fig, "fig14_sensitivity", "モデル計算", "EXP-010。誤差棒は総合指数の95%区間(ブートストラップ)")


def f15():
    p, i = R("EXP-008", "percolation"), R("EXP-008", "import_stop")
    fig, axs = plt.subplots(1, 2, figsize=(7.4, 3.2))
    for t, c in zip((.01, .03, .1), CAT, strict=False):
        z = p[p.tau == t]
        axs[0].plot(z.removed, z.functional, color=c, label=f"操業産出 τ={t}")
        axs[0].plot(z.removed, z.scc, color=c, ls=":", lw=1.4)
    axs[0].set(xlabel="停止した部門の割合", ylabel="残存割合", ylim=(0, 1.02), title="無作為停止")
    axs[0].legend(title="点線: 最大強連結成分", fontsize=7.5, title_fontsize=7.5)
    axs[1].plot(i.tau, i.remaining_output, color=BLUE, marker="o", ms=5)
    axs[1].set(xscale="log", xlabel="不可欠とみなす投入係数の閾値 τ", ylabel="残存産出の割合", ylim=(0, 1.02), title="輸入の全面停止(備蓄・代替なし)")
    axs[1].set_xticks([.005, .01, .02, .05, .1], ["0.005", "0.01", "0.02", "0.05", "0.1"])
    axs[1].minorticks_off()
    finish(fig, "fig15_cascade", "モデル計算", "EXP-008, 係数は日本2014年の実測、閾値τは仮定")


def f16():
    d, s = R("EXP-002", "countries"), json.loads((RESULTS / "EXP-002/summary.json").read_text(encoding="utf-8"))
    fig, ax = plt.subplots(figsize=(6, 3.8))
    x = d["pop"] / 1e6
    ax.scatter(x, d.import_share * 100, s=36, color=BLUE, ec="white", zorder=3)
    g = np.geomspace(.4, 1500, 50)
    ax.plot(g, 100 * 10 ** (s["intercept"] + s["slope"] * np.log10(g)), color=INK2, lw=1.2, ls="--")
    for _, r in d.iterrows():
        if r.iso in ("MLT", "LUX", "IRL", "NOR", "AUS", "JPN", "USA", "CHN", "IND", "DEU", "BRA"):
            ax.annotate(r.iso, (r["pop"] / 1e6, r.import_share * 100), xytext=(5, 4), textcoords="offset points", fontsize=8)
    ax.set(xscale="log", yscale="log", xlabel="人口 [百万人]", ylabel="輸入 / 国内総供給 [%]")
    ax.set_yticks([5, 10, 20, 50], ["5", "10", "20", "50"])
    ax.minorticks_off()
    ax.set_title(f"傾き {s['slope']:.2f}  (95%区間 {s['slope_ci95'][0]:.2f} – {s['slope_ci95'][1]:.2f}),  n = {s['n']}", fontsize=9)
    finish(fig, "fig16_import_vs_population", "実測データ", "WIOD 2014 (D001), WDI (D010), EXP-002")


def f17():
    d, q = R("EXP-006", "samples"), R("EXP-006", "quantiles")
    fig, ax = plt.subplots(figsize=(6.4, 3.4))
    for (s, k), c in zip((("S1", 1.), ("S1", .7), ("S7", 1.), ("S8b", 1.)), CAT, strict=False):
        v = d[(d.scenario == s) & (d.q == k)].P_m
        n, u = len(v), np.sort(v[np.isfinite(v)])
        fr = q[(q.scenario == s) & (q.q == k)].feasible_fraction.iloc[0]
        ax.plot(u, np.arange(1, len(u) + 1) / n, color=c, label=f"{s}, q={k}: 実行可能 {fr:.0%}")
    ax.set(xscale="log", xlabel="最小人口 [百万人]", ylabel="標本の累積割合", ylim=(0, 1.02))
    ax.legend(fontsize=8, loc="center right")
    finish(fig, "fig17_uncertainty", "モデル計算", "EXP-006。割合は仮定した範囲内の標本比であり、確率ではない")


def f18():
    d = R("EXP-007", "trajectories")
    fig, axs = plt.subplots(1, 3, figsize=(7.4, 3.1), sharey=True)
    for ax, (r, y) in zip(axs, ((.5, 10), (.9, 10), (.99, 100)), strict=True):
        for t, c, l in zip(sorted(d.tfr.unique(), reverse=True), CAT, ("2.07(置換)", "1.42", "1.15"), strict=False):
            z = d[(d.tfr == t) & (d.rho == r) & (d.reserve == y)]
            ax.plot(z.year.clip(lower=1), z.service, color=c, label=l)
        ax.set(xscale="log", title=f"ρ={r}, 備蓄{y}年分", xlabel="停止後の年数", ylim=(0, 1.05))
    axs[0].set_ylabel("サービス水準(初期=1)")
    axs[0].legend(title="合計特殊出生率", fontsize=8, title_fontsize=8)
    finish(fig, "fig18_longrun", "計算例", "EXP-007, 初期人口2000万人・q=0.7は例示の仮定")


def f19():
    d = R("EXP-005", "living_standard")
    fig, ax = plt.subplots(figsize=(6, 3.4))
    for a, c in zip((0., .3, .6), CAT, strict=False):
        z = d[(d.automation == a) & np.isfinite(d.P_m)]
        ax.plot(z.q, z.P_m, color=c, label=f"α = {a}")
        ax.axvline(z.q.max(), color=c, lw=1, ls=":")
    ax.set(yscale="log", xlabel="生活水準 q(日本2014年=1)", ylabel="最小人口 [百万人]")
    ax.legend(title="点線: 実行可能な最大の q(格子上)", title_fontsize=8, fontsize=8)
    plain_log(ax)
    finish(fig, "fig19_critical_living", "モデル計算", "EXP-005, S1を基準")


def f20():
    d = R("EXP-009", "heat")
    fig, ax = plt.subplots(figsize=(6, 3.2))
    ax.plot(d.area_kkm2 * 1e3, d.q_max_wm2, color=BLUE)
    ax.axvline(32424, color=INK2, lw=1, ls=":")
    ax.text(30000, 250, "関東地方の面積", fontsize=8, ha="right", color=INK2)
    ax.axhline(3, color=INK2, lw=1, ls="--")
    ax.text(12, 3.4, "放射のみの極限(大面積)", fontsize=8, color=INK2)
    ax.set(xscale="log", yscale="log", xlabel="面積 [km²]", ylabel="許容排熱密度 [W/m²](ΔT = 1 K)")
    finish(fig, "fig20_heat", "モデル計算", "EXP-009, 箱モデル")


def f21():
    r = list(csv.DictReader((ROOT / "papers/follow_up_studies.csv").open(encoding="utf-8")))
    g = nx.DiGraph([(d, x["no"]) for x in r for d in x["depends_on"].split(",")])
    lay = {n: max(len(p) for p in nx.all_simple_paths(g, "000", n)) - 1 if n != "000" else 0 for n in g}
    pos, ti = {}, {x["no"]: x["title"] for x in r}
    ti["000"] = "第0論文"
    mx = max(sum(v == l for v in lay.values()) for l in set(lay.values()))
    for l in sorted(set(lay.values())):
        ns = sorted((n for n in g if lay[n] == l), key=lambda n: (np.mean([pos[p][1] for p in g.predecessors(n)]) if l else 0) * -1)
        for i, n in enumerate(ns):
            pos[n] = (l * 5.2, -(i + .5) * mx / len(ns))
    fig, ax = plt.subplots(figsize=(14, 8))
    for a, b in g.edges:
        ax.annotate("", (pos[b][0] - .1, pos[b][1]), (pos[a][0] + .1, pos[a][1]), arrowprops=dict(arrowstyle="-", color="#cfcfcf", lw=.8))
    for n, (x, y) in pos.items():
        ax.plot(x, y, "o", color=BLUE if n != "000" else ORANGE, ms=6, zorder=3)
        t = ti[n]
        ax.text(x + .12, y, f"{n} {t if len(t) <= 17 else t[:16] + '…'}", fontsize=7, va="center", zorder=4, bbox=dict(fc="white", ec="none", pad=.3, alpha=.85))
    ax.axis("off")
    ax.set_xlim(-.3, max(x for x, _ in pos.values()) + 5)
    finish(fig, "fig21_followups", "概念図", "暫定案。papers/follow_up_studies.csv")


if __name__ == "__main__":
    pick = sys.argv[1:] or [k[1:] for k in sorted(globals()) if len(k) == 3 and k[0] == "f" and k[1:].isdigit()]
    for k in pick:
        globals()[f"f{k}"]()
    print("生成:", " ".join(pick), "|", "OK")
