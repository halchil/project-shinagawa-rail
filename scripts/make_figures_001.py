"""第001論文の図。  使い方: uv run python scripts/make_figures_001.py [番号 ...]

量的な図は results/ の値だけを使う。各図に 概念図 / 合成データ / 解析 の区分を刻印する。
"""
import csv
import json
import sys

import networkx as nx
import numpy as np
import pandas as pd
import yaml
from make_figures import boxes, plain_log
from matplotlib.patches import Circle, FancyBboxPatch, Polygon

from shinagawa_rail import config
from shinagawa_rail.multicell import network as nw
from shinagawa_rail.multicell import theory as th
from shinagawa_rail.multicell.layers import LAYER_JA
from shinagawa_rail.multicell.scenarios import SCENARIOS
from shinagawa_rail.paths import RESULTS, ROOT
from shinagawa_rail.visualization.style import (
    AQUA,
    BLUE,
    CAT,
    GREEN,
    INK,
    INK2,
    MAGENTA,
    NEUTRAL,
    ORANGE,
    SEQ,
    VIOLET,
    YELLOW,
    plt,
)

OUT = ROOT / "papers/001_multicellular_civilization/figures"
R = lambda e, t: pd.read_csv(RESULTS / f"EXP-{e}" / f"{t}.csv")
J = lambda e: json.loads((RESULTS / f"EXP-{e}" / "summary.json").read_text(encoding="utf-8"))
COL = {"S0": BLUE, "S7": ORANGE, "S8": AQUA, "S3": YELLOW, "S1": MAGENTA, "S6": GREEN}      # 構造と色の対応は全図で固定
NAME = {**nw.STRUCTURES, "S0": "全球統合", "S8b": "独立+備蓄2倍", "S2": "分散"}
SHORT = {"D0": "平常", "D1": "接続停止12週", "D2": "物流制限3年", "D3": "広域災害", "D4": "電力・燃料3割減", "D5": "輸送費用増大", "D6": "人口減少", "D7": "更新能力0.3倍",
         "D8": "単一資源の障害", "D9": "技術進歩", "D10": "高度自動化", "D11": "大規模エネルギー", "D12": "独立な局所障害", "D13": "伝播する障害"}
CM = plt.matplotlib.colors.LinearSegmentedColormap.from_list("seq", SEQ)
FJ = {"AGR": "農業", "FOOD": "食品", "LIGHT": "軽工業", "CHEM": "化学", "MINR": "窯業", "METAL": "金属", "ELEC": "電子・電機", "MACH": "機械", "RND": "研究開発"}
SYN = "合成データ+実測係数+仮定"


def finish(fig, name, kind, src=""):
    fig.supxlabel(f"[{kind}] {src}", fontsize=7, color=INK2, x=0.995, ha="right")
    OUT.mkdir(parents=True, exist_ok=True)
    fig.savefig(OUT / f"{name}.svg", metadata={"Date": None})
    fig.savefig(OUT / f"{name}.pdf", metadata={"CreationDate": None})
    plt.close(fig)


def heat(ax, Z, x, y, fmt="{:.2f}", vmin=None, vmax=None, fs=7.5):
    im = ax.imshow(Z, cmap=CM, vmin=vmin, vmax=vmax, aspect="auto")
    ax.set_xticks(range(len(x)), x)
    ax.set_yticks(range(len(y)), y)
    ax.grid(False)
    ax.spines[:].set_visible(False)
    ax.tick_params(length=0)
    for i in range(Z.shape[0]):
        for j in range(Z.shape[1]):
            if np.isfinite(Z[i, j]):
                ax.text(j, i, fmt.format(Z[i, j]), ha="center", va="center", fontsize=fs, color="white" if im.norm(Z[i, j]) > .5 else INK)
    return im


def fig01():
    rows = [("細胞膜", "境界での選別", "検疫・関税・接続の遮断", "輸送量 F と遮断係数", "工学的に有効だが貨物も止まる"),
            ("代謝", "物質とエネルギーの収支", "産業連関・在庫の更新", "代謝方程式 (5.1)", "数学的に同型(保存則)"),
            ("ミトコンドリア", "電力への変換", "発電・燃料転換", "電力層と燃料層", "類似のみ"),
            ("核・遺伝情報", "作り方の保存", "設計データ・技能・標準", "知識 H", "類似のみ。文明の知識は細胞間で複製できる"),
            ("幹細胞・分化", "機能の特化", "専門細胞への集約", "域内生産比率 s", "工学的に有効。規模の経済が必要"),
            ("血管", "階層的な輸送", "物流網", "辺の容量 U", "類似のみ。文明網は木構造に限らない"),
            ("免疫", "侵入の検知と隔離", "障害の隔離", "伝播モデル D13", "類似のみ。検知は未モデル化"),
            ("細胞分裂", "設備一式の複製", "文明種子による再構築", "成長率 g、組立比率 ψ", "数学的に同型(指数増殖)。ψ<1で破れる"),
            ("アポトーシス", "個体のための細胞死", "対応なし", "―", "倫理上も機能上も対応させない")]
    fig, ax = plt.subplots(figsize=(7.4, 4.3))
    ax.axis("off")
    t = ax.table(cellText=rows, colLabels=["生物", "抽象化した機能", "文明での候補", "本モデルの変数", "対応の種類(本研究の評価)"], colWidths=[.13, .19, .22, .18, .34], loc="center", cellLoc="left")
    t.auto_set_font_size(False)
    t.set_fontsize(7.4)
    t.scale(1, 1.75)
    for (i, j), c in t.get_celld().items():
        c.set_edgecolor("#d5e6f0")
        c.set_linewidth(.6)
        if i == 0:
            c.set_facecolor("#0b2545")
            c.set_text_props(color="white")
        elif j == 4:
            k = rows[i - 1][4]
            c.set_facecolor("#cce3fd" if k.startswith("数学") else "#e2f5ef" if k.startswith("工学") else "white")
    finish(fig, "fig01_bio_mapping", "概念図", "青=数学的に同型、緑=工学的に有効、白=類似または対応なし")


def fig02():
    L = [("0 設備", "工場・発電所", "数百人"), ("1 自治セル", "街区", "数千〜数万人"), ("2 生活圏", "水・医療・食料加工", "数十万人"), ("3 文明細胞", "設備更新まで閉じる", "数百万人〜"),
         ("4 文明組織", "機能を分担する細胞群", "数千万〜数億人"), ("5 文明器官", "半導体・基礎研究など", "同上(重なる)"), ("6 文明体", "文明全体", "数十億人")]
    fig, ax = plt.subplots(figsize=(7.2, 3.9))
    for i, (a, b, c) in enumerate(L):
        w = 2.4 + i * .95
        ax.add_patch(FancyBboxPatch((7 - w / 2, i * .82), w, .62, boxstyle="round,pad=0.02,rounding_size=0.08", fc=SEQ[min(i, 6)], ec="none"))
        ax.text(7, i * .82 + .31, a, ha="center", va="center", color="white" if i > 2 else INK, fontsize=9)
        ax.text(11.6, i * .82 + .31, b, va="center", fontsize=8)
        ax.text(.3, i * .82 + .31, c, va="center", ha="left", fontsize=8, color=INK2)
    ax.text(.3, 6.0, "人口の目安(仮定)", fontsize=8, color=INK2)
    ax.text(11.6, 6.0, "構成単位の例", fontsize=8, color=INK2)
    ax.set(xlim=(0, 15), ylim=(-.1, 6.4))
    ax.axis("off")
    finish(fig, "fig02_hierarchy", "概念図", "人口の目安は根拠区分C。Level 4 と 5 は入れ子ではない")


def fig03():
    fig, ax = plt.subplots(figsize=(7.2, 4.4))
    ax.add_patch(FancyBboxPatch((-3.9, -2.25), 7.8, 4.6, boxstyle="round,pad=0.05,rounding_size=0.5", fc="#f4faff", ec=BLUE, lw=2))
    N = {"E": (-2.6, 1.5, "エネルギー\n取得・変換", BLUE), "P": (0, 1.5, "工業生産\n(鉱物・製品)", BLUE), "Q": (2.6, 1.5, "生産設備の\n製造・更新", ORANGE), "F": (-2.6, 0, "食料・水", BLUE),
         "S": (0, 0, "備蓄 S", INK2), "K": (2.6, 0, "知識・技能 H\n情報処理", VIOLET), "H": (-2.6, -1.5, "人口 P\n生活・医療", BLUE), "G": (0, -1.5, "意思決定\n配分規則", VIOLET), "R": (2.6, -1.5, "再資源化\n廃棄・排熱", BLUE)}
    ax.set(xlim=(-6.2, 6.2), ylim=(-2.9, 2.9))
    boxes(ax, N, [("E", "P", ""), ("P", "Q", ""), ("Q", "K", ""), ("P", "S", ""), ("F", "H", ""), ("S", "H", ""), ("H", "G", ""), ("G", "R", ""), ("K", "S", ""), ("E", "F", ""), ("R", "S", "")], w=1.75, h=.74)
    for y, t, s in ((1.0, "輸入 F(j→i)", 1), (-.6, "輸出 F(i→j)", -1)):
        ax.annotate("", (-3.95 if s > 0 else -5.9, y), (-5.9 if s > 0 else -3.95, y), arrowprops=dict(arrowstyle="-|>", color=ORANGE, lw=2))
        ax.text(-4.95, y + .2, t, ha="center", fontsize=8)
    ax.annotate("", (5.9, .4), (3.95, .4), arrowprops=dict(arrowstyle="<|-|>", color=VIOLET, lw=2))
    ax.text(4.95, .6, "知識・情報", ha="center", fontsize=8)
    ax.text(0, 2.5, "境界(5種の境界は一致しない)", ha="center", va="center", fontsize=8, color=BLUE, bbox=dict(fc="white", ec="none", pad=1))
    finish(fig, "fig03_cell", "概念図", "橙=設備の自己更新と物質の接続、紫=情報")


def fig04():
    g = nw.build("S7", 32, 1e9 / 264, 3)
    p = g.pos / g.pos.max()
    lay = [("電力", BLUE), ("食料", GREEN), ("工業製品・設備", ORANGE), ("知識・情報", VIOLET)]
    fig, ax = plt.subplots(figsize=(7.2, 4.6))
    pr = lambda q, z: np.column_stack([q[:, 0] * 5 + q[:, 1] * 2, q[:, 1] * 1.15 + z])
    for z, (n, c) in enumerate(lay):
        z *= 1.5
        ax.add_patch(Polygon(pr(np.array([[-.04, -.06], [1.06, -.06], [1.06, 1.06], [-.04, 1.06]]), z), fc=c, alpha=.07, ec=c, lw=.8))
        q = pr(p, z)
        rng = np.random.default_rng(int(z * 2))
        for a, b in g.edges:
            if rng.random() < .85:
                ax.plot(*q[[a, b]].T, color=c, lw=.9, alpha=.65)
        ax.scatter(*q.T, s=15, color=c, ec="white", lw=.6, zorder=3)
        ax.text(7.55, z + .75, n, fontsize=9, va="center")
    for i in (5, 20):
        ax.plot([pr(p[i:i + 1], 0)[0, 0]] * 2, [pr(p[i:i + 1], 0)[0, 1], pr(p[i:i + 1], 4.5)[0, 1]], color=INK2, lw=.9, ls=":")
    ax.set(xlim=(-.4, 9.7), ylim=(-.2, 6))
    ax.axis("off")
    finish(fig, "fig04_multilayer", "合成データの概念図", "モジュール型(S7)、N=32。点線は同じ細胞。実在の配置ではない")


def fig05():
    s = R("103", "structures").set_index("structure")
    d = R("111", "designs")
    fig, ax = plt.subplots(figsize=(6.6, 4.3))
    q = d[d.structure != "S8"]
    m = ax.scatter(q.transport_budget, q.autonomy_1y, c=q.worst_D13, cmap=CM, s=13, lw=0)
    fig.colorbar(m, ax=ax, label="伝播する障害 D13 での最悪時 Φ", pad=.02)
    ax.axhline(.5, color=INK2, lw=.8)
    ax.axvline(.55, color=INK2, lw=.8)
    for x, y, t in ((.105, 1.06, "自律・低接続"), (3.0, 1.06, "自律・高接続"), (.105, -.07, "依存・低接続"), (3.0, -.07, "依存・高接続")):
        ax.text(x, y, t, fontsize=9, ha="left" if x < 1 else "right", va="center", weight="bold")
    ax.set(xscale="log", xlabel="輸送インフラ予算(接続性)", ylabel="1年自律性 A(全接続の遮断時)", ylim=(-.13, 1.12))
    plain_log(ax, "x")
    finish(fig, "fig05_quadrant", "モデル計算", f"EXP-111({len(q)}設計, {SYN})。境界線は説明用")
    assert len(s)


def fig06():
    fig, ax = plt.subplots(figsize=(7.2, 3.5))
    N = {"X": (-5.4, 0, "他の細胞", INK2), "S": (-1.2, 0, "在庫 S(i,k)", BLUE), "P": (-1.2, 1.7, "生産 P", BLUE), "C": (2.2, 1.7, "中間投入 A·P", BLUE), "H": (2.2, 0, "最終消費", BLUE), "I": (2.2, -1.7, "設備投資", ORANGE), "W": (5.4, 0, "廃棄・損失 L", INK2), "K": (-1.2, -1.7, "設備 K", ORANGE)}
    ax.set(xlim=(-6.5, 6.6), ylim=(-2.2, 2.2))
    boxes(ax, N, [("X", "S", ""), ("P", "S", ""), ("S", "C", ""), ("C", "P", ""), ("S", "H", ""), ("S", "I", ""), ("I", "K", ""), ("H", "W", ""), ("C", "W", "")], w=1.85, h=.7)
    ax.annotate("", (-1.95, 1.35), (-1.95, -1.35), arrowprops=dict(arrowstyle="-|>", color=ORANGE, lw=1.2, connectionstyle="arc3,rad=-0.35"))
    ax.text(-3.3, .22, "輸入×(1−損失)", fontsize=8, color=INK2, ha="center")
    ax.text(-2.75, -.95, "能力", fontsize=8, color=INK2, ha="center")
    finish(fig, "fig06_metabolism", "概念図", "再資源化は中間投入係数に含まれるため独立の流れにしない")


def fig07():
    fig, ax = plt.subplots(figsize=(7.2, 3.9))
    N = {"N": (-4, 1, "正常\nΦ≥0.95", BLUE), "B": (-1.1, 1, "緩衝\n備蓄で維持", BLUE), "D": (1.8, 1, "機能低下\n不足を配給", ORANGE), "C": (4.7, 1, "更新不能\nη<ηc", INK), "R": (-1.1, -.7, "復旧\n投資で回復", AQUA), "I": (-1.1, 2.7, "孤立運転\n域内だけで維持", VIOLET)}
    ax.set(xlim=(-5.3, 6), ylim=(-1.3, 3.3))
    boxes(ax, N, [("N", "B", "擾乱"), ("B", "D", "枯渇"), ("D", "C", "設備劣化"), ("D", "R", ""), ("R", "N", "", 0), ("B", "I", "遮断"), ("I", "N", "再接続")], w=1.75, h=.78)
    finish(fig, "fig07_states", "概念図", "状態名は説明用。モデルの状態変数は在庫と設備で連続である")


def fig08():
    s = R("103", "summary")
    o = ["S0", "S1", "S2", "S3", "S4", "S5", "S6", "S7", "S9", "S8", "S8b"]
    Z = s.pivot(index="scenario", columns="structure", values="worst").loc[list(SCENARIOS), o]
    fig, ax = plt.subplots(figsize=(7.4, 5))
    im = heat(ax, Z.to_numpy(), [f"{k}\n{n}" for k, n in zip(o, ("全球統合", "ハブ", "分散", "格子", "小世界", "尺度自由", "階層", "モジュール", "最適化", "独立", "独立+\n備蓄2倍"), strict=True)], [f"{k} {SHORT[k]}" for k in Z.index], vmin=.65, vmax=1)
    ax.tick_params(axis="x", labelsize=6.6)
    fig.colorbar(im, ax=ax, label="最悪時の機能維持率 Φ(48乱数の平均)", pad=.02)
    finish(fig, "fig08_structures", "モデル計算", f"EXP-103(N=32, 48乱数, {SYN})")


def fig09():
    u, o = R("101", "uniform").query("scenario=='S1'"), R("101", "optimal").query("scenario=='S1'")
    fig, (a, b) = plt.subplots(1, 2, figsize=(7.4, 3.3), width_ratios=[1.15, 1])
    c = {100: SEQ[2], 1000: SEQ[4], 8000: SEQ[6]}
    for P, g in u.groupby("population_m"):
        if P in c:
            a.plot(g.N, g.labour, color=c[P], marker="o", ms=4, label=f"総人口 {P:,}百万人")
            g0 = g.loc[g.labour.idxmin()]
            a.plot(g0.N, g0.labour, "o", ms=9, mfc="none", mec=c[P])
    a.axhline(float(o[o.population_m == 1000].labour.iloc[0]), color=ORANGE, lw=1.5, ls="--")
    a.text(1.05, .31, "機能別に最適化した場合(総人口1,000百万人)", fontsize=7.5, color=INK2)
    a.set(xscale="log", yscale="log", ylim=(.29, 3), xlabel="一律の分割数 N", ylabel="一人当たり必要労働 [FTE/人]", title="全機能を同じ数に分割")
    plain_log(a, "y")
    plain_log(a, "x")
    a.xaxis.set_major_locator(plt.matplotlib.ticker.LogLocator(base=10, subs=(1,)))
    a.legend(fontsize=7.5, loc="upper left")
    r = o[o.population_m == 1000].iloc[0]
    k = sorted(FJ, key=lambda s: r[f"catch_{s}"])
    b.barh([FJ[s] for s in k], [r[f"catch_{s}"] for s in k], color=BLUE, height=.62)
    for i, s in enumerate(k):
        b.text(r[f"catch_{s}"] * 1.08, i, f"{r[f'catch_{s}']:.3g}", va="center", fontsize=8)
    b.set(xscale="log", xlabel="最適な供給圏の人口 [百万人]", title="機能ごとの最適な供給圏", xlim=(.5, 400))
    plain_log(b, "x")
    b.xaxis.set_major_locator(plt.matplotlib.ticker.LogLocator(base=10, subs=(1,)))
    b.grid(axis="y", visible=False)
    finish(fig, "fig09_cost", "モデル計算", "EXP-101(シナリオS1, 生活水準0.7, 実測係数+仮定)。丸は最小点")


def fig10():
    g = R("104", "by_N")
    fig, ax = plt.subplots(1, 3, figsize=(7.4, 3.1), sharey=True)
    for a, c in zip(ax, ("D3", "D12", "D13"), strict=True):
        for s in ("S0", "S7", "S8", "S3"):
            q = g[(g.structure == s) & (g.scenario == c)]
            a.plot(q.N, q.worst, color=COL[s], marker="o", ms=3.5, label=f"{s} {NAME[s]}")
        a.set(xscale="log", title=f"{c} {SHORT[c]}", xlabel="細胞数 N")
        a.set_xscale("log", base=2)
        a.set_xticks([1, 8, 64, 1024], ["1", "8", "64", "1024"])
    ax[0].set_ylabel("最悪時の機能維持率 Φ")
    fig.legend(*ax[0].get_legend_handles_labels(), loc="outside upper center", ncols=4, fontsize=8)
    finish(fig, "fig10_phi_N", "モデル計算", f"EXP-104({SYN})。S0はN≤256のみ計算")


def _phase(ax, g, v, vmin=.3, vmax=1):
    Z = g.pivot(index="self_share", columns="transport_budget", values=v).sort_index(ascending=False)
    im = heat(ax, Z.to_numpy(), [f"{x:.2g}" for x in Z.columns], [f"{x:.2f}" for x in Z.index], vmin=vmin, vmax=vmax, fs=6)
    ax.tick_params(labelsize=7)
    return im


def fig11():
    g = R("105", "grid").query("capital_budget==1.3")
    fig, ax = plt.subplots(1, 3, figsize=(7.6, 3.2), sharey=True)
    for a, c in zip(ax, ("D3", "D12", "D13"), strict=True):
        im = _phase(a, g, f"worst_{c}")
        a.set(title=f"{c} {SHORT[c]}", xlabel="輸送インフラ予算")
    ax[0].set_ylabel("域内生産比率 s")
    fig.colorbar(im, ax=ax, label="最悪時 Φ", pad=.01)
    finish(fig, "fig11_phase", "モデル計算", f"EXP-105(S7, N=32, 設備予算1.3, 8乱数, {SYN})")


def fig12():
    s, r = J("107"), R("107", "network")
    fig, (a, b) = plt.subplots(1, 2, figsize=(7.4, 3.3))
    m = np.linspace(0, 1, 100)
    ec = th.eta_critical(m, s["delta"], s["rho"])
    a.fill_between(m, ec, .5, color=SEQ[0], lw=0)
    a.plot(m, ec, color=BLUE)
    a.text(.55, .33, "設備を維持できる", ha="center", fontsize=9)
    a.text(.55, .03, "設備を失う", ha="center", fontsize=9)
    q = r[r.structure == "S7"].assign(ok=lambda d: d.phi_100y >= .5)
    for ok, mk, n in ((True, "o", "8層モデル: 100年後 Φ≥0.5"), (False, "x", "8層モデル: Φ<0.5")):
        k = q[(q.ok == ok) & (q.eta <= .5)]
        a.scatter(k.capital_budget - 1, k.eta, marker=mk, s=20, color=ORANGE if ok else INK, label=n, zorder=3)
    a.set(xlabel="設備能力の余裕 m(8層モデルは 予算−1)", ylabel="設備更新能力 η", ylim=(0, .5), title="設備更新の成立条件")
    a.legend(fontsize=7, loc="upper right", frameon=True, framealpha=.9, edgecolor="none")
    g = R("105", "grid").query("capital_budget==1.3").copy()
    g["n"] = sum((g[f"worst_{c}"] >= .8).astype(int) for c in ("D0", "D2", "D3", "D12", "D13"))
    Z = g.pivot(index="self_share", columns="transport_budget", values="n").sort_index(ascending=False)
    heat(b, Z.to_numpy(float), [f"{x:.2g}" for x in Z.columns], [f"{x:.2f}" for x in Z.index], "{:.0f}", vmin=0, vmax=5)
    b.tick_params(labelsize=7)
    b.set(xlabel="輸送インフラ予算", ylabel="域内生産比率 s", title="Φ≥0.8 を保つ条件の数(5条件中)")
    finish(fig, "fig12_feasible", "解析+モデル計算", "命題5、EXP-107、EXP-105")


def fig13():
    d = R("111", "designs")
    ok = d[d.feasible]
    fig, (a, b) = plt.subplots(1, 2, figsize=(7.4, 3.4))
    for ax, y, lab in ((a, "robust", "障害時の最悪 Φ(D3, D12, D13の平均)"), (b, "autonomy_1y", "1年自律性")):
        ax.scatter(ok.cost, ok[y], s=9, color=NEUTRAL, lw=0, label="平常時に機能する設計")
        p = ok[ok.pareto].sort_values("cost")
        ax.scatter(p.cost, p[y], s=42, color=BLUE, ec="white", lw=1, zorder=3, label="非劣解")
        ax.set(xlabel="費用指数(最終消費に対する比)", ylabel=lab)
    for i, (x, y) in enumerate(ok[ok.pareto].sort_values("cost")[["cost", "robust"]].itertuples(index=False)):
        for ax, v in ((a, y), (b, ok.loc[(ok.cost == x), "autonomy_1y"].iloc[0])):
            ax.annotate(f"{i + 1}", (x, v), xytext=[(-8, 2), (0, -11), (8, 0), (0, 7), (-6, 6), (0, 6), (4, -12), (4, 6)][i % 8], textcoords="offset points", fontsize=8, ha="center", weight="bold")
    a.legend(fontsize=7.5, loc="lower right")
    finish(fig, "fig13_pareto", "モデル計算", f"EXP-111({len(d)}設計中 {len(ok)} が平常時に機能, {SYN})")


def fig14():
    p = R("109", "prcc").pivot(index="parameter", columns="output", values="prcc")
    p = p.loc[p.abs().max(axis=1).sort_values().index]
    tab = config.multicell_table()
    nm = lambda k: "伝播の強さ β" if k == "beta" else tab[k]["name"]
    fig, ax = plt.subplots(1, 3, figsize=(7.6, 3.4), sharey=True, sharex=True)
    for a, c in zip(ax, ("D3", "D12", "D13"), strict=True):
        v = p[f"S7_{c}"]
        a.barh([nm(k) for k in p.index], v, color=np.where(v >= 0, BLUE, ORANGE), height=.62)
        a.axvline(0, color=INK2, lw=.8)
        a.set(title=f"{c} {SHORT[c]}", xlabel="偏順位相関")
        a.grid(axis="y", visible=False)
    finish(fig, "fig14_sensitivity", "モデル計算", f"EXP-109(480標本, S7の最悪時Φ, {SYN})。青=正、橙=負")


def fig15():
    fig, ax = plt.subplots(figsize=(7.2, 3.6))
    ax.add_patch(FancyBboxPatch((-3.2, -1.75), 6.4, 3.5, boxstyle="round,pad=0.05,rounding_size=0.5", fc="#f4faff", ec=BLUE, lw=2))
    N = {"H": (-2, 1.1, "初期人口・技能", BLUE), "K": (0.05, 1.1, "知識・設計データ", VIOLET), "M": (2.1, 1.1, "母機 (1−ψ)の部品", ORANGE), "E": (-2, 0, "エネルギー設備", BLUE), "L": (.05, 0, "閉鎖生命維持", BLUE), "R": (2.1, 0, "資源探査・採掘", BLUE),
         "S": (-2, -1.1, "備蓄", INK2), "G": (.05, -1.1, "意思決定・統治", VIOLET), "Q": (2.1, -1.1, "再資源化", BLUE)}
    ax.set(xlim=(-5.2, 7.2), ylim=(-2.1, 2.1))
    boxes(ax, N, [], w=1.8, h=.66, fs=7.5)
    ax.annotate("", (5, 0), (3.35, 0), arrowprops=dict(arrowstyle="-|>", color=ORANGE, lw=2))
    ax.text(4.15, .3, "成長率 g", ha="center", fontsize=8)
    ax.add_patch(Circle((6, 0), .85, fc=SEQ[1], ec=BLUE, lw=1.5))
    ax.text(6, 0, "定常の\n文明細胞", ha="center", va="center", fontsize=8.5)
    ax.set_aspect("equal", adjustable="datalim")
    finish(fig, "fig15_seed", "概念図", "輸送する対象は完成した文明ではなく、再構築に必要な能力")


def fig16():
    fig, ax = plt.subplots(figsize=(7.2, 3.1))
    N = {"A": (-5, 1, "母文明体", BLUE), "B": (-2.5, 1, "文明種子の\n生産", BLUE), "C": (0, 1, "移動期間\n供給なし", ORANGE), "D": (2.5, 1, "資源取得", BLUE), "E": (5, 1, "指数成長\n設備・人口", BLUE), "F": (5, -.7, "定常の\n文明細胞", BLUE), "G": (2.5, -.7, "分割・多層化", BLUE), "H": (0, -.7, "新しい文明体", BLUE)}
    ax.set(xlim=(-6.1, 6.1), ylim=(-1.9, 1.7))
    boxes(ax, N, [("A", "B", ""), ("B", "C", ""), ("C", "D", ""), ("D", "E", ""), ("E", "F", ""), ("F", "G", ""), ("G", "H", "")], w=1.8, h=.78)
    ax.annotate("", (-5, .5), (-1, -.7), arrowprops=dict(arrowstyle="<|-|>", color=VIOLET, lw=1.3, ls="--", connectionstyle="arc3,rad=-0.25"))
    ax.text(-4.5, -.75, "情報だけの接続\n(4.2光年なら往復8.4年以上)", fontsize=8, color=INK2, ha="center")
    ax.text(0, -1.6, "未評価: 推進、減速、放射線、医学、閉鎖生命維持の長期実証", fontsize=8, color=INK2, ha="center")
    finish(fig, "fig16_expansion", "概念図", "各段階の実現性は示していない")


def fig17():
    fig, ax = plt.subplots(figsize=(7.2, 3.5))
    N = {"0": (-3.8, 1.2, "第000論文 v0.1\n(凍結)", INK2), "1": (0, 1.2, "第001論文\n分割と接続", BLUE), "P": (0, -.2, "変更候補リスト\n(未反映)", ORANGE), "S": (3.8, 1.2, "050 供給圏の実証\n051 障害の実証\n052 種子の閉包", BLUE), "O": (3.8, -1.2, "002–049\n個別研究", BLUE), "F": (-3.8, -1.2, "第000論文\n最終統合版", INK)}
    ax.set(xlim=(-5.2, 5.2), ylim=(-1.85, 1.95))
    boxes(ax, N, [("0", "1", "定義・係数"), ("1", "S", "未検証の仮定"), ("1", "P", ""), ("P", "F", "検証後に反映"), ("O", "F", "検証済みの値"), ("S", "O", "")], w=2.1, h=.92)
    finish(fig, "fig17_relation000", "概念図", "この作業では第000論文を変更していない")


def fig18():
    reg = yaml.safe_load((ROOT / "management/research_registry.yaml").read_text(encoding="utf-8"))["papers"]
    P = {p["id"]: p for p in reg if p["id"] != "000"}
    g = nx.DiGraph([(d, i) for i, p in P.items() for d in p["depends_on"] if d in P])
    g.add_nodes_from(P)
    dep = {}
    for i in nx.topological_sort(g):
        dep[i] = max([dep[j] + 1 for j in g.predecessors(i)], default=0)
    maj = list(dict.fromkeys(p["major"] for p in P.values()))
    col = {m: (CAT + [INK2, "#8aa0b0", "#b08a5a", "#5a8a8a"])[k] for k, m in enumerate(maj)}
    lev = {}
    for i in P:
        lev.setdefault(dep[i], []).append(i)
    fig, ax = plt.subplots(figsize=(7.4, 6.4))
    pos = {}
    for k in sorted(lev):
        c = sorted(lev[k], key=lambda i: (np.mean([pos[j][1] for j in g.predecessors(i)] or [0]), maj.index(P[i]["major"])) if k else (maj.index(P[i]["major"]), i))
        for y, i in enumerate(c):
            pos[i] = (k * 2.2, -(y + .5) / len(c) * 30)
    for a, b in g.edges:
        ax.annotate("", (pos[b][0] - .3, pos[b][1]), (pos[a][0] + .3, pos[a][1]), arrowprops=dict(arrowstyle="-", color=NEUTRAL, lw=.8, connectionstyle="arc3,rad=0.05"))
    for i, (x, y) in pos.items():
        ax.text(x, y, i, ha="center", va="center", fontsize=8, bbox=dict(fc="white", ec=col[P[i]["major"]], lw=1.6, boxstyle="round,pad=0.25"), zorder=3)
    for m in maj:
        ax.plot([], [], "s", color=col[m], label=m)
    ax.set(xlim=(-.7, max(dep.values()) * 2.2 + .7), ylim=(-31, .5))
    ax.axis("off")
    fig.legend(loc="outside upper center", ncols=5, fontsize=7.5)
    finish(fig, "fig18_dependencies", "研究計画", f"management/research_registry.yaml({len(P)}研究, 着手前提 {g.number_of_edges()}件)。000への反復更新は省略")


def fig19():
    r, s = R("107", "reduced"), J("107")
    n = R("107", "network")
    fig, (a, b) = plt.subplots(1, 2, figsize=(7.4, 3.2), sharey=True)
    for m, c in ((.1, SEQ[2]), (.3, SEQ[4]), (.8, SEQ[6])):
        q = r[r.margin == m]
        a.plot(q.eta, q.h_star, color=c, label=f"余裕 m={m}")
        a.plot(q.eta.iloc[::8], q.h_numeric.iloc[::8], "o", ms=3, color=c)
        k = n[(n.structure == "S7") & np.isclose(n.capital_budget, 1 + m)]
        b.plot(k.eta, k.cap_100y, color=c, marker="o", ms=3.5, label=f"設備予算 {1 + m:g}")
    a.set(xlabel="設備更新能力 η", ylabel="健全な設備の割合 h", title="縮約モデル(線=解析解、点=数値積分)")
    b.set(xlabel="設備更新能力 η", title="8層モデル(100年後, S7, N=8)")
    a.legend(fontsize=7.5)
    b.legend(fontsize=7.5)
    finish(fig, "fig19_renewal", "解析+モデル計算", f"命題5、EXP-107。除却率 {s['delta']:.3f}/年、復旧率 {s['rho']}/年(仮定)")


def fig20():
    p, f = R("108", "percolation"), R("108", "function").query("tau==0.02")
    fig, (a, b) = plt.subplots(1, 2, figsize=(7.4, 3.3))
    for n, c in ((64, SEQ[2]), (256, SEQ[4]), (1024, SEQ[6])):
        q = p[(p.kind == "ER") & (p.N == n)]
        a.plot(q.f, q.giant * n ** (1 / 3), color=c, label=f"N={n}")
    a.axvline(.75, color=ORANGE, ls="--", lw=1.4)
    a.text(.76, 2.9, "理論値 0.75", fontsize=8, color=INK2)
    a.set(xlabel="除去した細胞の割合 f", ylabel="最大連結成分の割合 × N^(1/3)", title="ランダム網の接続: 曲線が1点で交わる", xlim=(.5, 1), ylim=(0, 3.2))
    a.legend(fontsize=7.5)
    for n, c in ((16, SEQ[2]), (32, SEQ[4]), (128, SEQ[6])):
        q = f[(f.structure == "S7") & (f.N == n)]
        b.plot(q.f, q.phi, color=c, marker="o", ms=3, label=f"N={n}")
    b.set(xlabel="停止した細胞の割合 f", ylabel="機能維持率 Φ", title="文明機能(S7): N とともに急峻にならない", ylim=(0, 1.03))
    b.legend(fontsize=7.5)
    finish(fig, "fig20_critical", "モデル計算", "EXP-108(合成データ)")


def fig21():
    d = R("110", "critical_delay").query("holding==0.05")
    s = J("110")["share_L_below_42y"]
    fig, (a, b) = plt.subplots(1, 2, figsize=(7.4, 3.3), width_ratios=[1.2, 1])
    pick = {"GOODS": BLUE, "MINERAL": ORANGE, "FOOD": AQUA, "FUEL": YELLOW}
    from shinagawa_rail.multicell.layers import LAYERS
    for k, c in pick.items():
        q = d[(d.layer == k) & (d.L_star > 0)]
        a.plot(q.population_m, q.L_star, color=c, marker="o", ms=4, label=LAYER_JA[LAYERS.index(k)])
    a.axhline(42, color=INK, lw=1.2, ls="--")
    a.text(.9e-3, 36, "42年(恒星間の最短)", fontsize=7.5, color=INK2, va="top")
    a.set(xscale="log", yscale="log", xlabel="移住先の人口 [百万人]", ylabel="自給が有利になる供給所要時間 L* [年]", title="供給所要時間の損益分岐")
    plain_log(a, "y")
    a.yaxis.set_major_locator(plt.matplotlib.ticker.LogLocator(base=10, subs=(1,)))
    a.legend(fontsize=7.5)
    x = [float(k) * 1e6 for k in s]
    b.plot(x, list(s.values()), color=BLUE, marker="o")
    for i, j in zip(x, s.values(), strict=True):
        b.annotate(f"{j:.2f}", (i, j), xytext=(0, 7), textcoords="offset points", fontsize=8, ha="center")
    b.set(xscale="log", ylim=(0, 1.08), xlabel="移住先の人口 [人]", ylabel="全機能で L*<42年 となる標本の割合", title="恒星間で完全自給が有利な割合")
    finish(fig, "fig21_delay", "解析", "EXP-110(左: 規模指数0.7、保有費5%/年。右: 4,000標本)")


def fig22():
    c = R("106", "central").query("N==32")
    u = R("106", "uncertainty")
    hz = list(dict.fromkeys(c.horizon))
    fn = list(dict.fromkeys(c.function))
    fig, (a, b) = plt.subplots(1, 2, figsize=(7.6, 3.6), sharey=True)
    for ax, s in ((a, .5), (b, 1.0)):
        Z = c[np.isclose(c.self_share, s)].pivot(index="function", columns="horizon", values="A").loc[fn, hz]
        im = heat(ax, Z.to_numpy(), hz, fn, vmin=0, vmax=1, fs=6.6)
        ax.tick_params(axis="x", labelsize=7, rotation=45)
        ax.set_title(f"域内生産比率 s={s:g}")
    fig.colorbar(im, ax=(a, b), label="自律性 A(i,k,T)", pad=.01)
    finish(fig, "fig22_autonomy", "モデル計算", f"EXP-106(細胞人口3,125万人, {SYN})。50年より先は外挿")
    assert len(u)


def fig23():
    r = R("104", "risk")
    p = config.multicell()["hazard_share"]
    fig, ax = plt.subplots(figsize=(6, 3.3))
    for i, s in enumerate(("S0", "S7", "S8")):
        q = r[(r.structure == s) | (r.N == 1)].sort_values("N")
        x = q.N * 1.04 ** (i - 1)
        ax.errorbar(x, q.p_loss, yerr=[(q.p_loss - q.lo).clip(lower=0), (q.hi - q.p_loss).clip(lower=0)], color=COL[s], marker="o", ms=4, lw=1.8, elinewidth=1, label=f"{s} {NAME[s]}")
    n = np.array([1, 2, 4, 8, 16, 32])
    ax.plot(n, p ** n, color=INK, ls="--", lw=1.2, label="全細胞が同時に停止する確率 $p^N$")
    ax.set_xscale("log", base=2)
    ax.set_xticks(n, n)
    ax.set(xlabel="細胞数 N", ylabel="最悪時 Φ<0.5 となる確率", ylim=(-.01, .33))
    ax.legend(fontsize=8)
    finish(fig, "fig23_risk", "モデル計算", f"EXP-104(D12, 400乱数, 95%区間, {SYN})")


if __name__ == "__main__":
    ids = [f"{int(a):02d}" for a in sys.argv[1:]] or [f"{i:02d}" for i in range(1, 24)]
    for i in ids:
        globals()[f"fig{i}"]()
    if not sys.argv[1:]:
        with (OUT / "README.csv").open("w", encoding="utf-8-sig", newline="") as fh:
            csv.writer(fh).writerows([["file"], *[[f.name] for f in sorted(OUT.glob("*.svg"))]])
    print("figures:", len(ids))
