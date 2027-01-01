"""MCC-R1 静的部分: 文明の分割数と必要労働。

MVC-R1 (optimization/mvc.py) の係数を置き換えるだけで表す。分割数がすべて 1 で輸送補正がなければ MVC-R1 と一致する。
総人口 Π を固定し、部門 s を m_s か所で生産する。変わるのは次の二つ。
  最小規模: 各拠点が κM_s 以上 → 合計能力 ≥ m_s κ M_s
  輸送:     平均輸送距離 d(m) = g √(Π/ρ/m) に比例して運輸部門の投入を増減する
"""
from __future__ import annotations

from dataclasses import dataclass, replace

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp

from shinagawa_rail import config
from shinagawa_rail.optimization.mvc import Model
from shinagawa_rail.preprocessing.aggregate import SECTORS, TRADABLE, Economy, load_economy

TRANS, RND = SECTORS.index("TRANS"), SECTORS.index("RND")
TR = [SECTORS.index(s) for s in TRADABLE]
FUNCTIONS = [*TRADABLE, "RND"]


@dataclass(frozen=True)
class Haul:
    ref_km: float
    geometry: float
    density: float
    cost: float = 1.0          # 輸送費用の倍率

    @classmethod
    def default(cls, **kw):
        m = config.multicell()
        return cls(**({"ref_km": m["haul_ref"], "geometry": m["haul_geometry"], "density": m["density"]} | kw))

    def distance(self, population_m, sites):
        return self.geometry * np.sqrt(population_m * 1e6 / self.density / np.asarray(sites, float))


def economy(sites: dict[str, float], population_m: float, eco: Economy | None = None, haul: Haul | None = None) -> Economy:
    """分割数 sites を反映した経済係数。haul=None なら輸送補正をしない。"""
    eco = eco or load_economy()
    M, A = eco.M.copy(), eco.A.copy()
    for s in TRADABLE:
        i = SECTORS.index(s)
        M[i] *= sites.get(s, 1)
        if haul:
            A[TRANS, i] = eco.A[TRANS, i] * haul.cost * haul.distance(population_m, sites.get(s, 1)) / haul.ref_km
    return replace(eco, M=M, A=A)


def model(sites, population_m, scenario="S1", haul: Haul | None = None, eco=None, **params) -> Model:
    sc = config.scenarios()[scenario]
    p = config.parameters(**{**sc["params"], **params})
    p["knowledge_staff"] *= sites.get("RND", 1)
    m = Model(p, sc["tech"], dict(sc["allow"]), economy(sites, population_m, eco, haul))
    if m.allow["goods"] == 0:             # 全部門を国内生産(z=1固定)とする場合、大定数Ωの上限は意味を持たないので外す
        m.hi = [np.inf if t == "switch" else h for t, h in zip(m.tag, m.hi, strict=True)]
    return m


def required_labour(m: Model, population_m: float, relax=False) -> float:
    """総人口を固定したときの一人当たり必要労働 [FTE/人]。これを文明の維持コストとする。実行不可能なら inf。"""
    k = m.tag.index("labour")
    row = m.rows[k].copy()
    row[m.idx["P"]] = 0.0
    hi = list(m.hi)
    hi[k] = np.inf
    lb, ub = m.lb.copy(), m.ub.copy()
    lb[m.idx["P"]] = ub[m.idx["P"]] = population_m
    r = milp(row, constraints=LinearConstraint(np.array(m.rows), m.lo, hi), bounds=Bounds(lb, ub),
             integrality=np.zeros(m.N) if relax else m.integ, options={"mip_rel_gap": 1e-6, "time_limit": 20})
    return float(r.fun / population_m) if r.x is not None else np.inf


def cost(sites, population_m, scenario="S1", haul=None, eco=None, relax=True, **params) -> float:
    return required_labour(model(sites, population_m, scenario, haul, eco, **params), population_m, relax)


def uniform(n) -> dict[str, float]:
    return dict.fromkeys(FUNCTIONS, n)


def per_capita_output(scenario="S1", population_m=1e4, **params) -> np.ndarray:
    """規模制約が効かないときの一人当たり産出 ξ_s [k$/人/年]。"""
    p = {**params, "scale_multiplier": 1e-9, "knowledge_staff": 0.0}
    m = model(uniform(1), population_m, scenario, None, **p)
    k = m.tag.index("labour")
    row, hi = m.rows[k].copy(), list(m.hi)
    row[m.idx["P"]], hi[k] = 0.0, np.inf
    lb, ub = m.lb.copy(), m.ub.copy()
    lb[m.idx["P"]] = ub[m.idx["P"]] = population_m
    s = milp(row, constraints=LinearConstraint(np.array(m.rows), m.lo, hi), bounds=Bounds(lb, ub))
    return s.x[m.idx["cap"]] / population_m


def threshold_population(scenario="S1", **params) -> dict[str, float]:
    """機能 s の複製が無償になる供給人口 P_s = κM_s/ξ_s [百万人](命題2)。"""
    p = config.parameters(**{**config.scenarios()[scenario]["params"], **params})
    xi, eco = per_capita_output(scenario, **params), load_economy()
    out = {s: p["scale_multiplier"] * eco.M[SECTORS.index(s)] / xi[SECTORS.index(s)] for s in TRADABLE}
    out["RND"] = p["knowledge_staff"] / (eco.lab[RND] * xi[RND])
    return out


def optimal_sites(population_m, scenario="S1", haul=None, grid=None, sweeps=4, **params) -> tuple[dict, float]:
    """機能ごとの分割数を座標降下で最適化する(grid は候補となる拠点数)。"""
    haul = haul or Haul.default()
    grid = grid if grid is not None else np.unique(np.round(np.geomspace(1, 4096, 49)).astype(int))
    th = threshold_population(scenario, **params)
    m = {s: float(grid[np.argmin(abs(grid - max(1, population_m / th[s])))]) for s in FUNCTIONS}
    best = cost(m, population_m, scenario, haul, **params)
    for _ in range(sweeps):
        old = best
        for s in FUNCTIONS:
            j = int(np.argmin(abs(grid - m[s])))
            for step in (1, -1):
                while 0 <= j + step < len(grid):
                    c = cost({**m, s: float(grid[j + step])}, population_m, scenario, haul, **params)
                    if c >= best - 1e-10:
                        break
                    j, best = j + step, c
                    m[s] = float(grid[j])
        if old - best < 1e-9:
            break
    return m, best
