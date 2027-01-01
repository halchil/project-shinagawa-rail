"""モンテカルロ法と Sobol' 感度分析。

P_min は実行不可能な標本では定義されず(無限大とみなす)、そのままでは分散を計算できない。順位相関には 1/P_min を、
Sobol' 指数には有界な h = P_ref/(P_ref + P_min) ∈ [0,1](実行不可能のとき 0, P_ref=1000万人)を用いる。
"""
from __future__ import annotations

import os
from concurrent.futures import ProcessPoolExecutor

import numpy as np
from scipy.stats import qmc

from shinagawa_rail import config

# 子プロセスの BLAS を単一スレッドにし、プロセス並列との過剰競合を防ぐ(spawn 時に継承される)
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_v, "1")

P_REF = 10.0


def workers() -> int:
    return max(1, min(8, (os.cpu_count() or 2) // 2))


def scale(u: np.ndarray, names: list[str], ranges: dict | None = None) -> np.ndarray:
    tab, ranges = config.parameter_table(), ranges or {}
    out = np.empty_like(u)
    for j, n in enumerate(names):
        lo, hi = ranges.get(n, (tab[n]["low"], tab[n]["high"]))
        if tab[n]["dist"] == "loguniform":
            out[:, j] = np.exp(np.log(lo) + u[:, j] * (np.log(hi) - np.log(lo)))
        else:
            out[:, j] = lo + u[:, j] * (hi - lo)
    return out


def _eval(args):
    from shinagawa_rail.optimization.mvc import build
    scenario, names, row, objective = args
    m = build(scenario, **dict(zip(names, row, strict=True)))
    s = m.solve(objective, relax=True)   # 整数条件を緩和(緩和誤差は EXP-009 で評価)
    if s.status == "error":
        return (np.nan,) * 3
    return (s.P, s.A, s.E) if s.status == "optimal" else (np.inf,) * 3


def _solve_p(job):
    from shinagawa_rail.optimization.mvc import build
    scenario, overrides, limits = job
    return build(scenario, **overrides).solve("P", limits).P


def pmap_population(jobs: list[tuple[str, dict, dict | None]]) -> list[float]:
    """独立な最小人口問題を並列に解く。結果は jobs の順。"""
    with ProcessPoolExecutor(workers()) as ex:
        return list(ex.map(_solve_p, jobs, chunksize=8))


def evaluate(scenario, names, X, objective="P") -> np.ndarray:
    jobs = [(scenario, names, r, objective) for r in X]
    with ProcessPoolExecutor(workers()) as ex:
        return np.array(list(ex.map(_eval, jobs, chunksize=32)))


def sample(n, d, seed):
    return qmc.LatinHypercube(d, rng=np.random.default_rng(seed)).random(n)


def sobol(scenario, names, m, seed, ranges=None, boot=200):
    """Saltelli 型サンプリングと Jansen 推定量。評価回数 2^m (d+2)。"""
    d, N = len(names), 2 ** m
    u = qmc.Sobol(2 * d, rng=np.random.default_rng(seed)).random_base2(m)
    A, B = u[:, :d], u[:, d:]
    blocks = [A, B] + [np.where(np.arange(d) == i, B, A) for i in range(d)]
    Y = evaluate(scenario, names, scale(np.vstack(blocks), names, ranges))[:, 0]
    y = np.where(np.isinf(Y), 0.0, P_REF / (P_REF + Y)).reshape(d + 2, N)
    good = np.isfinite(y).all(0)              # 求解エラーを含む標本行は全推定量から除外し、件数を報告する
    y, n_bad = y[:, good], int((~good).sum())
    y = y - y[:2].mean()                      # 中心化により一次指数の推定分散を下げる
    N = y.shape[1]

    def est(ix):
        a, b, ab = y[0, ix], y[1, ix], y[2:, ix]
        v = np.var(np.concatenate([a, b]))
        return (b * (ab - a)).mean(1) / v, ((a - ab) ** 2).mean(1) / (2 * v)   # Saltelli 2010 / Jansen

    S1, ST = est(np.arange(N))
    rng = np.random.default_rng(seed)
    bs = np.array([est(rng.integers(0, N, N)) for _ in range(boot)])
    infeasible = float(np.isinf(Y.reshape(d + 2, -1)[:2][:, good]).mean())
    return S1, ST, 1.96 * bs[:, 0].std(0), 1.96 * bs[:, 1].std(0), infeasible, n_bad
