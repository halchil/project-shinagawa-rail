"""物質収支: 使用中ストック U・備蓄 S・散逸 W の3プールモデル。

年間需要 m(定常では廃棄量に等しい)のうち rho を回収する。
  U(t+1) = U + m_eff - o,  S(t+1) = S + rho*o + ext - m_eff - out,  W(t+1) = W + (1-rho)*o
回収物はいったん S に入るため、回収と投入の二重計上は生じない。
"""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np

# 上部大陸地殻の平均元素濃度 [質量比] Rudnick & Gao (L081)
CRUST = {"fe": 0.0392, "al": 0.0815, "cu": 28e-6, "p": 655e-6, "ag": 53e-9}


def depletion_time(stock: float, demand: float, rho: float) -> float:
    """備蓄 S0 が尽きるまでの年数の解析解 T = S0 / ((1-rho) m)。rho=1 では無限大。"""
    if not 0 <= rho <= 1:
        raise ValueError("回収率は 0..1")
    loss = (1 - rho) * demand
    return np.inf if loss == 0 else stock / loss


@dataclass
class MaterialRun:
    in_use: np.ndarray
    reserve: np.ndarray
    dissipated: np.ndarray
    satisfied: np.ndarray  # 需要充足率


def simulate(in_use0: float, reserve0: float, lifetime: float, rho: float, years: int,
             extraction: float = 0.0) -> MaterialRun:
    U, S, W = np.empty(years + 1), np.empty(years + 1), np.empty(years + 1)
    sat = np.empty(years)
    U[0], S[0], W[0] = in_use0, reserve0, 0.0
    target = in_use0
    for t in range(years):
        o = U[t] / lifetime                       # 廃棄
        pool = S[t] + rho * o + extraction        # 投入可能量
        need = target - (U[t] - o)                # ストック維持に必要な投入
        put = min(pool, need)
        U[t + 1] = U[t] - o + put
        S[t + 1] = pool - put
        W[t + 1] = W[t] + (1 - rho) * o
        sat[t] = put / need if need > 0 else 1.0
    return MaterialRun(U, S, W, sat)


def rock_requirement(primary: dict[str, float], recovery: float) -> tuple[float, str]:
    """普通岩を共通原料とするときの必要岩石量。元素は同じ岩石から同時に回収されるため最大値で決まる。"""
    r = {e: primary[e] / (CRUST[e] * recovery) for e in primary}
    e = max(r, key=r.get)
    return r[e], e
