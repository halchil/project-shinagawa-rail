"""自律性 A(i,k,T) と接続性の指標。

A(i,k,T) = min_{0≤t≤T} min(1, S_iso(i,k,t)/D(i,k,t)): 外部接続を時刻0に全て失った細胞iの機能kの充足率の最小値。
需要が0の機能は「該当なし」(NaN) とし、1 とは数えない(需要のない機能を自律的とみなさないため)。
"""
from __future__ import annotations

from dataclasses import replace

import numpy as np

from shinagawa_rail.multicell import network as nw
from shinagawa_rail.multicell.dynamics import Design, simulate
from shinagawa_rail.multicell.layers import LAYERS, TRADED

HORIZONS = {"1日": 1 / 365.25, "1週": 1 / 52, "1か月": 1 / 12, "1年": 1, "10年": 10, "50年": 50, "100年": 100, "500年": 500, "1000年": 1000}
FUNCTIONS = ["エネルギー", "食料", "水", "工業", "設備更新", "医療", "情報", "知識", "人口再生産"]


def autonomy(supply, demand) -> float:
    """定義式。supply, demand は時系列。"""
    s, d = np.asarray(supply, float), np.asarray(demand, float)
    ok = d > 0
    return float(np.minimum(1, s[ok] / d[ok]).min()) if ok.any() else np.nan


def closed_form(p, d, stock, T) -> float:
    """命題4: 一定の供給p、需要d、備蓄stockのとき、備蓄がある間は1、尽きた後は p/d。"""
    if d <= 0:
        return np.nan
    return 1.0 if p >= d or stock >= (d - p) * T else p / d


def isolate(d: Design, i: int) -> Design:
    """細胞iだけを取り出す。"""
    net = nw.make(d.net.pos[i:i + 1], [], d.net.module[i:i + 1])
    pick = lambda a: a[i:i + 1]
    return replace(d, net=net, pop=pick(d.pop), cap=pick(d.cap), kval=pick(d.kval), ecap=np.zeros((0, len(LAYERS))),
                   reserve=pick(d.reserve), need=pick(d.need), volume=np.zeros(0))


def horizon_table(d: Design, i: int, slow: dict, years=50) -> np.ndarray:
    """9機能×9期間。50年までは週次計算、以後は準定常値の外挿と遅い過程(知識・人口)の解析式による。"""
    o = simulate(isolate(d, i), weeks=52 * years)
    r = np.minimum.accumulate(o["sk"], axis=0)                      # 期間内の最小値
    k = {n: j for j, n in enumerate(LAYERS)}
    P = d.pop[i]
    Hs = min(1.0, slow["rnd_share"] * P / slow["knowledge_staff"])
    out = np.empty((len(FUNCTIONS), len(HORIZONS)))
    for j, T in enumerate(HORIZONS.values()):
        w = r[min(len(r) - 1, int(T * 52))]
        goods, elec = w[k["GOODS"]], w[k["ELEC"]]
        out[:, j] = [min(elec, w[k["FUEL"]]), w[k["FOOD"]], w[k["WATER"]], goods, w[k["EQUIP"]], min(w[k["SERV"]], goods, elec),
                     min(elec, goods + (1 - goods) * np.exp(-T / slow["ict_life"])),
                     Hs + (1 - Hs) * np.exp(-T / slow["generation"]),
                     min(1.0, (slow["tfr"] / slow["replacement"]) ** (T / slow["generation"]))]
    return out


def connectivity(d: Design) -> dict:
    """接続性の8つの側面(平常時)。"""
    o, net, m = simulate(d, weeks=30), d.net, nw.metrics(d.net)
    n, t = net.n, TRADED
    need = d.need[:, t].sum()
    prod = d.cap[:, t] / (1 + d.margin[t])
    dep = np.maximum(d.need[:, t] - prod, 0).sum() / need
    div = 0.0
    if len(net.edges):
        W = np.zeros((n, n))
        W[net.edges[:, 0], net.edges[:, 1]] = W[net.edges[:, 1], net.edges[:, 0]] = d.volume
        q = W / np.maximum(W.sum(1, keepdims=True), 1e-300)
        div = float(np.mean(1 / np.maximum((q**2).sum(1), 1e-300) * (W.sum(1) > 0)))
        hops = float(net.length.mean())
    return dict(reachable=1.0 if m["components"] == 1 and n > 1 else 0.0, exchange=o["trade"].mean() / need, dependence=dep, partner_diversity=div,
                alternative_paths=m["edge_disjoint"], capacity=float(d.ecap.sum() / need), mean_link_km=hops if len(net.edges) else 0.0,
                upkeep=float(net.length.sum()), algebraic_connectivity=m["algebraic_connectivity"], modularity=m["modularity"])
