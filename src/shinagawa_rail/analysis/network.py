"""産業ネットワーク: 中心性・強連結成分・連鎖的機能停止・パーコレーション。

エッジ i→j は「j が i の産出を投入として用いる」こと。a_ij >= tau のとき i は j に不可欠とみなす。
tau は代替不可能性の未知の閾値であり、値を掃引して結論の頑健性を調べる。
"""
from __future__ import annotations

import networkx as nx
import numpy as np


def graph(A: np.ndarray, tau: float) -> nx.DiGraph:
    g = nx.DiGraph()
    g.add_nodes_from(range(len(A)))
    i, j = np.nonzero((A >= tau) & ~np.eye(len(A), dtype=bool))
    g.add_weighted_edges_from(zip(i.tolist(), j.tolist(), A[i, j].tolist(), strict=True))
    return g


def cascade(A: np.ndarray, tau: float, capacity: np.ndarray) -> np.ndarray:
    """操業率 f_j = min(cap_j, min_{i: a_ij>=tau} f_i) の最大不動点(単調減少反復で一意に到達)。"""
    crit = (A >= tau) & ~np.eye(len(A), dtype=bool)
    f = np.asarray(capacity, float).copy()
    for _ in range(len(A) + 1):
        g = np.minimum(f, np.where(crit, f[:, None], np.inf).min(0))
        if np.array_equal(g, f):
            return f
        f = g
    return f


def percolation(A, x, tau, fractions, trials, rng):
    """ランダム停止に対する (最大強連結成分の割合, 連鎖後の操業産出割合) の平均。"""
    n, out = len(A), []
    g0 = graph(A, tau)
    for fr in fractions:
        a, b = [], []
        for _ in range(trials):
            down = rng.permutation(n)[: int(round(fr * n))]
            cap = np.ones(n)
            cap[down] = 0
            h = g0.subgraph(set(range(n)) - set(down.tolist()))
            a.append(max((len(c) for c in nx.strongly_connected_components(h)), default=0) / n)
            b.append(float(cascade(A, tau, cap) @ x / x.sum()))
        out.append((fr, np.mean(a), np.mean(b), np.std(b)))
    return np.array(out)
