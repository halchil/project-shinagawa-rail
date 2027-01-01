"""コーホート要因法による人口モデル(1歳階級, 移民なし)。

死亡率は Gompertz-Makeham 形 mu(a) = c + B e^{g a}(様式化した仮定, 平均寿命約84年)。
"""
from __future__ import annotations

import numpy as np

AGES = np.arange(0, 111)


def survival(B: float = 1.1e-5, g: float = 0.101, c: float = 2e-4) -> np.ndarray:
    """a 歳から a+1 歳までの生存確率。最終年齢は 0。"""
    mu = c + B * np.exp(g * (AGES + 0.5))
    s = np.exp(-mu)
    s[-1] = 0.0
    return s


def life_expectancy(s: np.ndarray) -> float:
    lx = np.concatenate([[1.0], np.cumprod(s[:-1])])
    return float(np.sum(lx) - 0.5)


def fertility(tfr: float, mean: float = 31.0, sd: float = 5.0) -> np.ndarray:
    w = np.exp(-0.5 * ((AGES - mean) / sd) ** 2) * ((AGES >= 15) & (AGES < 50))
    return tfr * w / w.sum()


def stable_ages(s: np.ndarray) -> np.ndarray:
    lx = np.concatenate([[1.0], np.cumprod(s[:-1])])
    return lx / lx.sum()


def replacement_tfr(s: np.ndarray, female: float = 0.488) -> float:
    lx = np.concatenate([[1.0], np.cumprod(s[:-1])])
    f1 = fertility(1.0)
    return float(1.0 / (female * np.sum(f1 * lx)))


def project(n0: np.ndarray, tfr: float, years: int, s: np.ndarray | None = None,
            female: float = 0.488) -> np.ndarray:
    """各年の年齢別人口 (years+1, 111)。"""
    s = survival() if s is None else s
    f = fertility(tfr)
    out = np.empty((years + 1, len(AGES)))
    out[0] = n0
    for t in range(years):
        births = female * np.sum(f * out[t])
        out[t + 1, 1:] = out[t, :-1] * s[:-1]
        out[t + 1, 0] = births
    return out
