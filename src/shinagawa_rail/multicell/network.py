"""文明細胞の配置と接続構造。総輸送予算(容量×距離)を全構造で等しくする。座標・接続はすべて合成データ。"""
from __future__ import annotations

from dataclasses import dataclass

import networkx as nx
import numpy as np
from scipy.sparse.csgraph import minimum_spanning_tree
from scipy.spatial.distance import cdist

STRUCTURES = {"S0": "全球完全統合", "S1": "中央集権ハブ", "S2": "分散(ランダム幾何)", "S3": "格子", "S4": "スモールワールド",
              "S5": "スケールフリー", "S6": "階層", "S7": "モジュール", "S8": "完全独立", "S9": "最適化"}


@dataclass
class Net:
    pos: np.ndarray            # km
    edges: np.ndarray          # E×2
    length: np.ndarray         # km
    module: np.ndarray         # 所属モジュール

    @property
    def n(self):
        return len(self.pos)

    def graph(self) -> nx.Graph:
        g = nx.Graph()
        g.add_nodes_from(range(self.n))
        g.add_edges_from(map(tuple, self.edges))
        return g


def make(pos, edges, module=None) -> Net:
    e = np.array(sorted({(min(a, b), max(a, b)) for a, b in edges if a != b}), int).reshape(-1, 2)
    d = np.linalg.norm(pos[e[:, 0]] - pos[e[:, 1]], axis=1) if len(e) else np.zeros(0)
    return Net(pos, e, np.maximum(d, 1.0), np.zeros(len(pos), int) if module is None else module)


def _connect(D, edges):
    """最小全域木の辺を足して連結にする(孤立は S8 だけに許す)。"""
    t = minimum_spanning_tree(D).tocoo()
    g = nx.Graph()
    g.add_nodes_from(range(len(D)))
    g.add_edges_from(edges)
    for a, b, _ in sorted(zip(t.row.tolist(), t.col.tolist(), t.data.tolist(), strict=True), key=lambda x: x[2]):
        if not nx.has_path(g, a, b):
            g.add_edge(a, b)
    return list(g.edges)


def positions(n, area_km2, rng) -> np.ndarray:
    """準格子に擾乱を加えた配置。細胞の面積は等しいとみなす。"""
    side, m = np.sqrt(area_km2), int(np.ceil(np.sqrt(n)))
    g = np.array([(i, j) for i in range(m) for j in range(m)], float)[:n] + 0.5
    return (g + rng.uniform(-0.3, 0.3, (n, 2))) * side / m


def modules(n, rng_pos) -> np.ndarray:
    """空間を約√N個のブロックに分ける。"""
    q = max(1, int(round(np.sqrt(np.sqrt(n)))))
    s = rng_pos.max(0) * (1 + 1e-9)
    ij = np.floor(rng_pos / s * q).astype(int)
    lab = ij[:, 0] * q + ij[:, 1]
    return np.unique(lab, return_inverse=True)[1]


def build(kind: str, n: int, area_km2: float, seed: int, degree: int = 4) -> Net:
    pos = positions(n, area_km2, np.random.default_rng([seed, 1]))   # 配置は構造によらず同じ
    rng = np.random.default_rng([seed, 2])
    D, mod = cdist(pos, pos), modules(n, pos)
    if n == 1 or kind == "S8":
        return make(pos, [], mod)
    near = np.argsort(D, axis=1)[:, 1:]
    if kind == "S0":
        e = [(i, j) for i in range(n) for j in range(i)]
    elif kind == "S1":
        h = int(np.argmin(D.sum(1)))
        e = [(h, j) for j in range(n)]
    elif kind == "S2":                    # 距離で減衰する確率で接続
        p = np.exp(-D / (np.sqrt(area_km2) / np.sqrt(n)))[np.triu_indices(n, 1)]
        i, j = np.triu_indices(n, 1)
        k = rng.choice(len(p), min(len(p), degree * n // 2), replace=False, p=p / p.sum())
        e = _connect(D, list(zip(i[k].tolist(), j[k].tolist(), strict=True)))
    elif kind in ("S3", "S4"):
        m = int(np.ceil(np.sqrt(n)))
        e = [(i, i + 1) for i in range(n - 1) if (i + 1) % m] + [(i, i + m) for i in range(n - m)]
        if kind == "S4":                  # 辺の1割を遠距離へ張り替え
            e = [(a, int(rng.integers(n))) if rng.random() < .1 else (a, b) for a, b in e]
            e = _connect(D, [(a, b) for a, b in e if a != b])
    elif kind == "S5":
        g = nx.barabasi_albert_graph(n, min(degree // 2, n - 1), seed=int(rng.integers(1 << 30)))
        lab = rng.permutation(n)
        e = [(int(lab[a]), int(lab[b])) for a, b in g.edges]
    elif kind == "S6":                    # 各モジュールの中心→全体の中心への木
        c = {q: int(np.where(mod == q)[0][np.argmin(D[np.ix_(mod == q, mod == q)].sum(1))]) for q in np.unique(mod)}
        root = min(c.values(), key=lambda i: D[i].sum())
        e = [(i, c[mod[i]]) for i in range(n)] + [(r, root) for r in c.values()]
    elif kind == "S7":                    # モジュール内は密、モジュール間は隣接組に最短の1本
        e = [(i, int(j)) for i in range(n) for j in near[i] if mod[i] == mod[j]][: n * n]
        qs = np.unique(mod)
        k = {q: 0 for q in range(n)}
        e2 = []
        for i, j in sorted(e, key=lambda t: D[t]):
            if i < j and k[i] < degree + 1 and k[j] < degree + 1:
                e2.append((i, j))
                k[i] += 1
                k[j] += 1
        cen = np.array([pos[mod == q].mean(0) for q in qs])
        for a in range(len(qs)):
            for b in np.argsort(np.linalg.norm(cen - cen[a], axis=1))[1:3]:
                I, J = np.where(mod == qs[a])[0], np.where(mod == qs[b])[0]
                u, v = np.unravel_index(np.argmin(D[np.ix_(I, J)]), (len(I), len(J)))
                e2.append((int(I[u]), int(J[v])))
        e = _connect(D, e2)
    else:
        raise ValueError(kind)
    return make(pos, e, mod)


def metrics(net: Net) -> dict:
    g = net.graph()
    n, E = net.n, len(net.edges)
    L = nx.laplacian_matrix(g).toarray().astype(float) if n > 1 else np.zeros((1, 1))
    lam = np.linalg.eigvalsh(L)
    comm = [set(np.where(net.module == q)[0].tolist()) for q in np.unique(net.module)]
    return dict(edges=E, mean_degree=2 * E / n, algebraic_connectivity=float(lam[1]) if n > 1 else 0.0,
                modularity=float(nx.community.modularity(g, comm)) if E else 0.0,
                clustering=float(nx.average_clustering(g)), max_degree=max(dict(g.degree).values()),
                components=nx.number_connected_components(g), total_length_km=float(net.length.sum()),
                edge_disjoint=float(nx.edge_connectivity(g)) if n > 1 else 0.0)
