"""MCC-R1 動的部分: 文明細胞の代謝方程式を週単位で積分する。

S(i,k,t+1) = S + P − C(中間投入・消費・投資) + ΣF(j→i)(1−損失) − ΣF(i→j) − L(溢れ)
循環(再生資源 R)は WIOD の投入係数に含まれるため独立の項にしない(二重計上の防止)。金額で測った実質量を用いる。
情報・知識は複製できるため保存則を課さず、autonomy.py で別に扱う。

配分の規則(モデルの仮定):
  生産: 連結成分ごとに稼働率をそろえ、需要と備蓄の補充を賄う
  輸送: 「入手可能量/必要量」を成分内でそろえる流れを、抵抗=距離の最小二乗流で求め、容量で切る
  利用: 不足時は全用途を同率で削減する。投入係数≥τの資源は不可欠で、充足率の最小値が生産を縛る
"""
from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np
from scipy import sparse
from scipy.sparse.csgraph import connected_components

from shinagawa_rail import config
from shinagawa_rail.multicell.layers import ESSENTIAL, LAYERS, TRADED, load_layers
from shinagawa_rail.multicell.network import Net

WEEK = 1 / 52.0
K = len(LAYERS)


@dataclass
class Design:
    """同じ総人口・設備予算・輸送予算・備蓄から作った文明の設計。"""
    net: Net
    pop: np.ndarray            # 百万人
    cap: np.ndarray            # N×K 能力 [十億$/週]
    kval: np.ndarray           # N×K 設備の価値 [十億$]
    ecap: np.ndarray           # E×K 辺の容量 [十億$/週]
    reserve: np.ndarray        # N×K 目標備蓄 [十億$]
    need: np.ndarray           # N×K 定常時の域内必要量 [十億$/週](列和=総産出)
    loss: np.ndarray           # K 損失率 [1/km]
    tau: float
    margin: np.ndarray         # K 能力/定常需要 − 1
    duplication: float         # 能力1単位に要した設備 / 規模の経済を使い切った場合
    volume: np.ndarray         # E 平常時の設計流量 / 細胞の平均必要量


@dataclass
class Shock:
    """外部擾乱 d(t)。各関数は週 t を受け取り倍率を返す。None は擾乱なし。"""
    name: str = "平常"
    cap: object = None         # t -> N×K または K
    link: object = None        # t -> E またはスカラー(容量の倍率)
    link_loss: float = 1.0
    labour: object = None      # t -> スカラー
    demand: object = None      # t -> スカラー(人口)
    invest: object = None      # t -> スカラー(更新能力)
    destroy: dict = field(default_factory=dict)   # t -> N×K の残存率
    contagion: dict | None = None
    onset: int = 20


def capital_units(y, y0, a):
    """能力 y の設備1か所の費用(規模の経済を使い切った単価=1)。y<y0 で (y0/y)^(1-a) 倍割高。"""
    y = np.asarray(y, float)
    with np.errstate(divide="ignore", invalid="ignore"):
        return np.where(y > 0, y * np.maximum(1.0, np.where(y > 0, y0 / np.maximum(y, 1e-300), 1)) ** (1 - a), 0.0)


def site_counts(n, population_m, threshold, endowment) -> np.ndarray:
    """専門細胞の数。規模の経済を使い切れる数と、資源をもつ細胞の数の小さい方。"""
    k = np.minimum(np.round(np.asarray(endowment) * n), np.floor(population_m / threshold))
    return np.clip(k, 1, n).astype(int)


def shares(n, s, sites, rng, endowment=None, penalty=1.0) -> tuple[np.ndarray, np.ndarray]:
    """N×K の生産能力の配分と設備費倍率。s は域内生産比率、残りを各層 sites[k] 個の専門細胞が等分する。

    資源を持たない細胞での生産は設備費が penalty 倍になる(低品位資源や代替技術を使うとみなす)。
    """
    w, pen = np.full((n, K), 1 / n), np.ones((n, K))
    for k in np.nonzero(TRADED)[0]:
        order = rng.permutation(n)
        w[:, k] = s / n
        w[order[:sites[k]], k] += (1 - s) / sites[k]
        if endowment is not None:
            pen[order[max(1, int(round(endowment[k] * n))):], k] = penalty
    return w, pen


def potential(net: Net, alive=None):
    """重み付きラプラシアンの擬似逆行列、連結成分、接続行列。"""
    n, E = net.n, len(net.edges)
    alive = np.ones(E, bool) if alive is None else alive
    w = np.where(alive, 1 / net.length, 0.0)
    B = sparse.csr_matrix((np.r_[np.ones(E), -np.ones(E)], (np.r_[np.arange(E), np.arange(E)], np.r_[net.edges[:, 0], net.edges[:, 1]])),
                          shape=(E, n))
    L = (B.T @ sparse.diags(w) @ B)
    ncomp, comp = connected_components(L, directed=False)
    onehot = np.zeros((n, ncomp))
    onehot[np.arange(n), comp] = 1
    if not w.any():
        return np.zeros((n, n)), onehot, B, w
    proj = onehot / onehot.sum(0) @ onehot.T              # 零空間(各成分の定数ベクトル)への射影
    m = w[w > 0].mean()
    return np.linalg.inv(L.toarray() + proj * m) - proj / m, onehot, B, w


def design(net: Net, *, s=None, sites=None, seed=0, pop=None, budget_to_stock=False, share=None, **ov) -> Design:
    p, lay, eco = config.multicell(**ov), config.multicell_layers(), load_layers()
    n, Pi = net.n, p["total_population"]
    s = p["self_share"] if s is None else s
    sites = site_counts(n, Pi, eco.threshold, lay["endowment"]) if sites is None else sites
    pop = np.full(n, Pi / n) if pop is None else pop
    w, pen = shares(n, s, sites, np.random.default_rng([seed, 3]), lay["endowment"], p["resource_penalty"]) if share is None else share
    Y = eco.steady(p["capital_budget"]) * Pi * WEEK               # 定常の総産出 [十億$/週]
    y0 = eco.y * eco.threshold * WEEK
    # 設備予算: 規模の経済を使い切った場合の必要設備 × capital_budget。層ごとに能力倍率 g を解く
    unit = eco.k / WEEK                                           # 週能力1単位の設備価値
    margin, cap, need, prod = np.zeros(K), np.zeros((n, K)), np.zeros((n, K)), w * Y
    sv = K - 1                                                    # サービスは最後の層。他層の配置が決まってから域内必要量に合わせる
    for k in range(K):
        if k == sv:
            kv = capital_units(cap, y0, p["scale_exponent"]) * pen * unit
            fin = np.outer(pop, eco.c * WEEK) + eco.delta * WEEK * np.outer(kv.sum(1), eco.b)
            fix = eco.delta * WEEK * eco.b[sv] * p["capital_budget"] * unit[sv] + eco.A[sv, sv]
            w[:, sv] = (fin[:, sv] + prod[:, :sv] @ eco.A[sv, :sv]) / (1 - fix) / Y[sv]
            prod[:, sv] = w[:, sv] * Y[sv]
        lo, hi = 0.0, 10.0
        for _ in range(60):
            g = (lo + hi) / 2
            lo, hi = (g, hi) if (capital_units(g * Y[k] * w[:, k], y0[k], p["scale_exponent"]) * pen[:, k]).sum() < p["capital_budget"] * Y[k] else (lo, g)
        cap[:, k], margin[k] = lo * Y[k] * w[:, k], lo - 1
    kval = capital_units(cap, y0, p["scale_exponent"]) * pen * unit
    need = np.outer(pop, eco.c * WEEK) + eco.delta * WEEK * np.outer(kval.sum(1), eco.b) + prod @ eco.A.T
    res = np.array(lay["reserve_weeks"], float) * p["reserve_scale"]
    side = np.sqrt(Pi * 1e6 / p["density"])
    budget = p["transport_budget"] * (Y * TRADED).sum() * 0.52 * side  # 全交易可能財を無作為な2点間の平均距離だけ運ぶ能力 [十億$ km/週]
    E = len(net.edges)
    if E:
        X, one, B, we = potential(net)
        inj = np.where(TRADED, prod - need, 0)
        f = np.abs(we[:, None] * (B @ (X @ inj)))
        vol = f.sum(1) / (Y * TRADED).sum() * n
        f = f + 0.1 * Y * TRADED / E                              # 設計流に比例した容量+一律の最低容量(総需要の1割を全辺で等分)
        ecap = f * budget / (f * net.length[:, None]).sum()
    else:
        ecap, vol = np.zeros((0, K)), np.zeros(0)
        if budget_to_stock:                                       # 使わない輸送予算を備蓄へ振り替える(仮定: 備蓄2倍)
            res = res * 2
    ideal = p["capital_budget"] * Y.sum()
    return Design(net, pop, cap, kval, ecap, need * res, need, np.array(lay["loss_per_1000km"]) / 1e3 * p["transport_loss"],
                  p["critical_tau"], margin, ideal / cap.sum(), vol)


def simulate(d: Design, shock: Shock | None = None, weeks=260, seed=0, record=False, check=False) -> dict:
    eco, sh, net = load_layers(), shock or Shock(), d.net
    n, E, rng = net.n, len(net.edges), np.random.default_rng([seed, 4])
    A, c, b = eco.A, eco.c * WEEK, eco.b
    crit = (A >= d.tau).astype(float)                             # crit[k,j]=1: k は j に不可欠
    bcrit = b >= d.tau
    X, one, B, we = potential(net) if E else (None, np.eye(n), None, None)
    base = (X, one)
    if E:
        U, V = B.maximum(0).T.tocsr(), (-B).maximum(0).T.tocsr()   # 辺→始点、辺→終点
    S = d.reserve + d.need
    h = np.ones((n, K))
    ideal_inv = eco.delta * WEEK * d.kval
    infected = np.zeros(n)                                        # 残り感染週数
    immune = np.zeros(n)
    adj = np.zeros((n, n))                                        # 接触の強さ=平常時の取引量
    if E:
        adj[net.edges[:, 0], net.edges[:, 1]] = adj[net.edges[:, 1], net.edges[:, 0]] = d.volume
    out = {k: np.empty(weeks) for k in ("phi", "phi_exp", "phi_ess", "phi_min_cell", "min_k", "geo", "ess_pop", "deficit", "caprem", "flow_km", "trade", "dead_pop")}
    sk_hist, cell_hist = np.empty((weeks, K)), np.empty((weeks, n)) if record else None
    err = 0.0
    W0, Wx = np.full(K, 1 / K), c / c.sum()                       # 主指標は層の等加重。支出加重・必需加重を併記する
    We = ESSENTIAL / ESSENTIAL.sum()
    f_get = lambda g, t, dflt=1.0: dflt if g is None else g(t)
    for t in range(weeks):
        if t in sh.destroy:
            h = h * sh.destroy[t]
        cm = np.asarray(f_get(sh.cap, t)) * f_get(sh.labour, t)
        pop = d.pop * f_get(sh.demand, t)
        link = np.broadcast_to(np.asarray(f_get(sh.link, t), float), (E,)) if E else None
        if sh.contagion and t >= sh.onset:
            q = sh.contagion
            if t == sh.onset:
                infected[rng.choice(n, max(1, int(round(q["seed_share"] * n))), replace=False)] = q["weeks"]
            sick = infected > 0
            guard = 1 - q.get("membrane", 0.0)
            press = 1 - np.exp(-q["beta"] * guard * (adj @ sick))
            new = (~sick) & (immune <= 0) & (rng.random(n) < press)
            cm = cm * np.where(sick, 1 - q["damage"], 1.0)[:, None]
            if E and q.get("membrane"):
                link = link * np.where(sick[net.edges].any(1), 1 - 0.5 * q["membrane"], 1.0)   # 遮断は貨物も減らす
            immune = np.where(sick & (infected == 1), q["immune"], np.maximum(immune - 1, 0))
            infected = np.where(new, q["weeks"], np.maximum(infected - 1, 0))
        X, one = base if not E or link.any() else (None, np.eye(n))   # 全接続の遮断時は各細胞が孤立
        capt = d.cap * h * cm
        # 投資: 除却の補填 + 損耗の復旧(年率50%)
        inv = (ideal_inv + d.kval * np.maximum(1 - h, 0) * 0.5 * WEEK).sum(1) * f_get(sh.invest, t)
        final = np.outer(pop, c) + np.outer(inv, b)
        # 生産計画: 成分ごとに、レオンチェフ需要と備蓄補充を能力に比例して分担
        nd = d.need * f_get(sh.demand, t)
        gross = nd + np.clip(d.reserve + nd - S, -nd, None) / 4
        cs, gs = one.T @ capt, one.T @ gross
        util_t = one @ np.clip(gs / np.maximum(cs, 1e-300), 0, 1)
        util = np.where(TRADED, util_t, np.clip(gross / np.maximum(capt, 1e-300), 0, 1))
        plan = capt * util
        need = final + plan @ A.T
        S0 = S
        lost = 0.0
        flow_km = trade = 0.0
        if E and link.any():
            res = need + d.reserve
            ratio = one @ ((one.T @ S) / np.maximum(one.T @ res, 1e-300))
            inj = np.where(TRADED, S - ratio * res, 0)
            f = we[:, None] * (B @ (X @ inj))
            lim = d.ecap * link[:, None]
            f = np.clip(f, -lim, lim)
            pos_, neg = np.maximum(f, 0), np.maximum(-f, 0)
            keep = np.exp(-np.outer(net.length, d.loss * sh.link_loss))
            for it in range(12):                                   # 在庫+到着を超える搬出を削る
                o, a_in = U @ pos_ + V @ neg, V @ (pos_ * keep) + U @ (neg * keep)
                avail = S + (a_in if it < 11 else 0)
                r = np.where(o > avail, avail / np.maximum(o, 1e-300), 1.0)
                if (r > 1 - 1e-12).all():
                    break
                pos_, neg = pos_ * r[net.edges[:, 0]], neg * r[net.edges[:, 1]]
            o, a_in = U @ pos_ + V @ neg, V @ (pos_ * keep) + U @ (neg * keep)
            S = np.maximum(S - o + a_in, 0)
            lost = (o - a_in).sum(0)
            flow_km, trade = float(((pos_ + neg) * net.length[:, None]).sum()), float((pos_ + neg).sum())
        r = np.minimum(1, S / np.maximum(need, 1e-300))
        gate = np.where(crit[None] > 0, r[:, :, None], 1.0).min(1)
        y = plan * gate
        rinv = np.where(bcrit, r, 1.0).min(1)
        used = np.outer(pop, c) * r + np.outer(inv * rinv, b) * r + (y @ A.T) * r
        S = S - used + y
        limit = 1.5 * d.reserve + 2 * d.need + 1e-12
        limit[:, ~TRADED] = 1.3 * d.need[:, ~TRADED]              # サービスは貯蔵できない
        spill = np.maximum(S - limit, 0)
        S = S - spill
        if check:
            err = max(err, float(np.abs(S.sum(0) - (S0.sum(0) - lost - used.sum(0) + y.sum(0) - spill.sum(0))).max() / S0.sum()))
        got = (inv * rinv)[:, None] * (d.kval / np.maximum(d.kval.sum(1, keepdims=True), 1e-300))
        wear = eco.delta * WEEK * h
        h = np.clip(h - wear + got / np.maximum(d.kval, 1e-300), 0, 1)
        pw = pop / pop.sum()
        phi_i = r @ W0
        out["phi"][t], out["phi_min_cell"][t] = pw @ phi_i, phi_i.min()
        sk = pw @ r
        sk_hist[t] = sk
        out["phi_exp"][t], out["phi_ess"][t] = sk @ Wx, sk @ We
        out["min_k"][t], out["geo"][t] = sk.min(), float(np.exp(np.log(np.maximum(sk, 1e-9)) @ W0))
        ess = r[:, ESSENTIAL].min(1)
        out["ess_pop"][t], out["dead_pop"][t] = pw @ (ess >= 0.8), pw @ (ess < 0.5)
        out["deficit"][t] = float(((1 - r) * np.outer(pop, c)).sum())
        out["caprem"][t] = float((d.cap * h).sum() / d.cap.sum())
        out["flow_km"][t], out["trade"][t] = flow_km, trade
        if record:
            cell_hist[t] = phi_i
    return out | {"sk": sk_hist, "cells": cell_hist, "mass_error": err, "final_S": S, "final_h": h}


def summarize(o: dict, onset=20, d: Design | None = None) -> dict:
    """指標。復旧時間は onset 以降の最小点から平常値の95%へ戻るまでの週数(戻らなければ計算期間の残り)。"""
    phi, T = o["phi"], len(o["phi"])
    pre = phi[max(0, onset - 5):onset].mean()
    j = onset + int(np.argmin(phi[onset:]))
    back = np.nonzero(phi[j:] >= 0.95 * pre)[0]
    dead = np.nonzero(o["ess_pop"][onset:] < 0.5)[0]
    return dict(pre=pre, mean=phi[onset:].mean(), worst=phi[onset:].min(),
                worst_exp=o["phi_exp"][onset:].min(), worst_ess=o["phi_ess"][onset:].min(), mean_exp=o["phi_exp"][onset:].mean(), worst_cell=o["phi_min_cell"][onset:].min(),
                min_k=o["min_k"][onset:].min(), geo=o["geo"][onset:].mean(), ess=o["ess_pop"][onset:].mean(),
                stopped_pop=o["dead_pop"][onset:].max(), deficit=o["deficit"][onset:].sum(),
                recovery=float(back[0]) if len(back) else float(T - j), recovered=float(len(back) > 0),
                caprem=o["caprem"][-1], survive=float(dead[0]) if len(dead) else float(T - onset),
                flow_km=o["flow_km"][onset:].mean(), trade=o["trade"][onset:].mean())
