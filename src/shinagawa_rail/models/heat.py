"""広域の排熱制約。

領域(一辺 L=√A)の混合層の熱収支。投入熱 Q は放射復元と水平移流で排出される:
  Q = dT * ( lam_r * L^2 + rho*cp*H*u * L )
移流項は断面積 H*L に比例するため、面積当たり許容排熱は規模とともに L^{-1} で低下する。
移流された熱は消滅せず域外へ移る(周辺環境への負荷として残る)。
"""
from __future__ import annotations

import numpy as np

RHO_CP = 1.2 * 1005.0  # 空気の体積熱容量 [J/m3/K]
SIGMA_SB = 5.670374419e-8


def capacity_gw(area_kkm2, dT, lam_r, H, u):
    """許容排熱量 [GW]。area は千km2。"""
    A = np.asarray(area_kkm2, float) * 1e9
    return dT * (lam_r * A + RHO_CP * H * u * np.sqrt(A)) / 1e9


def chords(dT, lam_r, H, u, lo=1e-3, hi=1e4, n=60):
    """凹関数 capacity_gw の折れ線下界 (傾き, 切片)。min_i(s_i A + c_i) ≤ capacity なので安全側。"""
    g = np.concatenate([[0.0], np.geomspace(lo, hi, n)])
    q = capacity_gw(g, dT, lam_r, H, u)
    s = np.diff(q) / np.diff(g)
    return s, q[:-1] - s * g[:-1]
