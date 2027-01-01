"""レオンチェフ型産業連関分析。 x = A x + y  →  x = (I - A)^{-1} y"""
from __future__ import annotations

import numpy as np


def coefficients(Z: np.ndarray, x: np.ndarray) -> np.ndarray:
    """投入係数 a_ij = z_ij / x_j。産出ゼロの部門は列をゼロとする。"""
    Z, x = np.asarray(Z, float), np.asarray(x, float)
    return np.divide(Z, x[None, :], out=np.zeros_like(Z), where=x[None, :] > 0)


def spectral_radius(M: np.ndarray) -> float:
    return float(np.max(np.abs(np.linalg.eigvals(M))))


def is_productive(A: np.ndarray) -> bool:
    """非負行列 A について rho(A)<1 ⇔ Hawkins-Simon 条件 ⇔ (I-A)^{-1} が存在し非負。"""
    A = np.asarray(A, float)
    if (A < 0).any():
        raise ValueError("投入係数は非負でなければならない")
    return spectral_radius(A) < 1.0


def total_output(A: np.ndarray, y: np.ndarray) -> np.ndarray:
    if not is_productive(A):
        raise ValueError("生産可能性条件 rho(A)<1 を満たさない: 有限の非負解は存在しない")
    return np.linalg.solve(np.eye(len(A)) - A, np.asarray(y, float))


def leontief_inverse(A: np.ndarray) -> np.ndarray:
    if not is_productive(A):
        raise ValueError("生産可能性条件 rho(A)<1 を満たさない")
    return np.linalg.inv(np.eye(len(A)) - A)


def reproduction_matrix(A, k, delta, b) -> np.ndarray:
    """設備更新を内生化した拡大投入係数 A + b (delta*k)^T。

    k_j: 産出1単位に必要な設備ストック, delta: 年間除却率, b: 投資財の部門構成(和=1)。
    rho < 1 が「設備を作る設備」まで含めた定常再生産の必要十分条件となる。
    """
    return np.asarray(A) + np.outer(b, np.asarray(delta) * np.asarray(k))
