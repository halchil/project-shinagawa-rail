"""外部供給停止後の長期動態(縮約): 人口コーホート × 設備ストック × 物質ストック。

サービス水準 s(t) = min(労働充足, 設備充足)。設備投資は物質充足率 theta で制約される。
  K(t+1) = (1-delta) K(t) + theta * u * min(必要投資, 目標)
"""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from shinagawa_rail.models import population
from shinagawa_rail.models.input_output import reproduction_matrix, total_output
from shinagawa_rail.preprocessing.aggregate import AUTOMATABLE, SECTORS, Economy


def labour_need(eco: Economy, P: float, q: float, sigma: float, kappa: float, alpha: float = 0.0,
                extra_per_capita: float = 0.0) -> float:
    """人口 P [百万人] を生活水準 q で維持する必要労働 [百万FTE](最小規模による遊休要員を含む)。

    エネルギー設備の投資・要員は extra_per_capita で外生的に与える(MILP には内生で含まれる)。
    """
    B = reproduction_matrix(eco.A, eco.k, eco.delta, eco.b)
    x = total_output(B, eco.c * q * P)
    w = np.array([AUTOMATABLE[s] for s in SECTORS])
    lab = eco.lab * (1 - alpha * w)
    return float(lab @ ((1 - sigma) * x + sigma * np.maximum(x, kappa * eco.M)) + extra_per_capita * P)


@dataclass
class LongRun:
    pop: np.ndarray
    capital: np.ndarray
    reserve: np.ndarray
    in_use: np.ndarray
    dissipated: np.ndarray
    service: np.ndarray

    def lifetime(self, threshold: float) -> float:
        """サービス水準が初めて threshold を下回る年。期間内に下回らなければ inf。"""
        below = np.nonzero(self.service < threshold)[0]
        return float(below[0]) if len(below) else np.inf


def run(eco: Economy, P0: float, years: int, tfr: float, rho: float, reserve_years: float, q=0.7, sigma=0.3,
        kappa=1.0, alpha=0.0, reinvest=True, material_life=20.0, extraction_share=0.0) -> LongRun:
    """物質は「設備に固定された代表金属」を1に規格化(初期 in_use=1)。

    reserve_years: 初期備蓄を定常投入量(=in_use/寿命)の年数で表す。extraction_share: 定常投入に対する域内採取。
    """
    s = population.survival()
    ages = population.stable_ages(s)
    pop = population.project(ages * P0, tfr, years, s)
    tot = pop.sum(1)
    work = pop[:, 15:65].sum(1)
    lam = eco.emp.sum() / eco.pop
    supply = lam * work / (work[0] / tot[0])          # 初期の就業率を生産年齢人口に固定
    K, S, U, W = np.ones(years + 1), np.empty(years + 1), np.empty(years + 1), np.zeros(years + 1)
    U[0], S[0] = 1.0, reserve_years / material_life
    serv = np.empty(years + 1)
    # 必要労働は人口の区分線形関数なので、格子上で一度だけ計算し補間する
    grid = np.linspace(0, tot.max() * 1.01, 400)
    need = np.interp(tot, grid, [labour_need(eco, g, q, sigma, kappa, alpha) for g in grid])
    for t in range(years + 1):
        u = min(1.0, supply[t] / need[t])
        per_cap_target = tot[t] / tot[0]              # 必要設備は人口に比例
        serv[t] = min(u, K[t] / per_cap_target)
        if t == years:
            break
        out = U[t] / material_life
        pool = S[t] + rho * out + extraction_share / material_life
        want_u = max(0.0, per_cap_target - (U[t] - out))
        put = min(pool, want_u) if reinvest else 0.0
        theta = 1.0 if want_u <= 1e-15 else put / want_u
        want_k = max(0.0, per_cap_target - (1 - eco.delta) * K[t])
        inv = theta * u * want_k if reinvest else 0.0
        K[t + 1] = (1 - eco.delta) * K[t] + inv
        U[t + 1], S[t + 1], W[t + 1] = U[t] - out + put, pool - put, W[t] + (1 - rho) * out
    return LongRun(tot, K, S, U, W, serv)
