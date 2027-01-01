"""縮約した解析モデル: 設備更新の分岐、危険分散、供給遅延と自律、文明種子。"""
from __future__ import annotations

import numpy as np
from scipy.optimize import brentq

from shinagawa_rail.multicell.layers import load_layers


# --- 命題5: 設備更新の分岐 -------------------------------------------------
def renewal_rhs(h, eta, m, delta, rho):
    """dh/dt = min(1,(1+m)h) η[δ+ρ(1−h)] − δh。hは健全な設備の割合、ηは更新能力、mは能力余裕、ρは復旧の速さ。"""
    return np.minimum(1.0, (1 + m) * h) * eta * (delta + rho * (1 - h)) - delta * h


def eta_critical(m, delta, rho):
    return delta / ((1 + m) * (delta + rho))


def renewal_equilibrium(eta, m, delta, rho):
    """安定平衡点 h*。"""
    if eta <= eta_critical(m, delta, rho):
        return 0.0
    h = eta * (delta + rho) / (delta + eta * rho)              # 不足がない領域
    if (1 + m) * h >= 1:
        return min(h, 1.0)
    return 1 + (delta / rho) * (1 - 1 / ((1 + m) * eta))       # 不足がある領域


def renewal_eigenvalue(eta, m, delta, rho):
    """平衡点での線形化の固有値(負なら安定)。h*=0 では (1+m)η(δ+ρ)−δ。"""
    h = renewal_equilibrium(eta, m, delta, rho)
    if h == 0:
        return (1 + m) * eta * (delta + rho) - delta
    return -(delta + eta * rho) if (1 + m) * h >= 1 else -(1 + m) * eta * rho * h


# --- 命題3: 危険分散 -------------------------------------------------------
def failure_distribution(n, p):
    """n個の独立な自律細胞が確率pで停止するときの (平均, 分散, 全停止の確率)。"""
    return 1 - p, p * (1 - p) / n, p**n


# --- 供給遅延と自律 --------------------------------------------------------
def local_cost(P, P0, a):
    """供給人口Pで自給するときの単位費用(規模の経済を使い切った場合=1)。"""
    return np.maximum(1.0, P0 / np.asarray(P, float)) ** (1 - a)


def critical_delay(P, P0, a, holding, freight=0.0):
    """自給が輸入より安くなる供給所要時間 L*[年]: 1+輸送費+保有費率×L = 自給費用。"""
    return np.maximum(0.0, (local_cost(P, P0, a) - 1 - freight) / holding)


# --- 文明の再生産と文明種子 --------------------------------------------------
def growth_rate(q: float, lam: float, lab: np.ndarray, budget=1.0) -> float:
    """一定の生活水準qで人口・設備が同率で増えるときの最大成長率 g [1/年]。

    ρ(A + (δ+g)·b kᵀ + q c lᵀ/λ) = 1 の解(家計を内生化したレオンチェフ動学。フォン・ノイマン型の均斉成長率)。
    """
    e = load_layers()
    M = lambda g: e.A + (e.delta + g) * budget * np.outer(e.b, e.k) + q * np.outer(e.c, lab) / lam
    rad = lambda g: np.abs(np.linalg.eigvals(M(g))).max() - 1
    return brentq(rad, -e.delta, 50) if rad(-e.delta) < 0 else np.nan


def seed_mass(T, g, delta, psi, horizon=0.0):
    """移住先で T 年かけて目標設備量(=1)に達するための初期輸送量(目標設備量に対する比)。

    設備は率gで作られ率δで失われる。作る設備の(1−ψ)は現地で作れず持参する。horizon は完成後に持参部品で維持する年数。
    """
    net = g - delta
    if net <= 0:
        return np.inf
    K0 = np.exp(-net * T)
    return K0 + (1 - psi) * (g / net * (1 - K0) + delta * horizon)


def lifetime(reserve, psi, delta):
    """完成後、持参した部品 reserve で維持できる年数(ψ=1 なら無限)。"""
    return np.inf if psi >= 1 else reserve / ((1 - psi) * delta)


def seed_population(P_target, r, T, floor):
    """T年後に P_target へ達する初期人口。floor は遺伝・技能などによる下限。"""
    return np.maximum(P_target * np.exp(-r * T), floor)
