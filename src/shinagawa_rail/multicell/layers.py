"""WIOD 日本2014年 56部門 → 8つの資源層への集約(実データの係数)。単位は十億ドル/年(人口百万人当たり)。"""
from __future__ import annotations

from dataclasses import dataclass
from functools import lru_cache

import numpy as np

from shinagawa_rail import config
from shinagawa_rail.models.input_output import coefficients, leontief_inverse
from shinagawa_rail.multicell.partition import threshold_population
from shinagawa_rail.paths import PROCESSED
from shinagawa_rail.preprocessing.aggregate import SECTORS, load_economy

LAYERS = ["ELEC", "FUEL", "WATER", "FOOD", "MINERAL", "GOODS", "EQUIP", "SERV"]
LAYER_JA = ["電力", "燃料", "水", "食料", "鉱物・金属", "工業製品", "設備・建設", "サービス"]
MAP = {"ELEC": ["D35"], "FUEL": ["B", "C19"], "WATER": ["E36", "E37-E39"], "FOOD": ["A01", "A02", "A03", "C10-C12"],
       "MINERAL": ["C23", "C24", "C25"],
       "GOODS": ["C13-C15", "C16", "C17", "C18", "C20", "C21", "C22", "C26", "C31_C32"],
       "EQUIP": ["C27", "C28", "C29", "C30", "C33", "F"]}
# 層の規模閾値を決める MVC-R1 の部門(層内で最も大きいものが律速)
SCALE_FROM = {"FOOD": ["AGR", "FOOD"], "MINERAL": ["MINR", "METAL"], "GOODS": ["LIGHT", "CHEM", "ELEC"], "EQUIP": ["MACH"]}
TRADED = np.array([1, 1, 1, 1, 1, 1, 1, 0], bool)      # サービスは細胞内でのみ供給する
ESSENTIAL = np.array([1, 0, 1, 1, 0, 0, 0, 0], bool)   # 電力・水・食料


@dataclass(frozen=True)
class LayerEconomy:
    A: np.ndarray      # 投入係数(国産+輸入) K×K
    c: np.ndarray      # 最終消費 [十億$/年/百万人]
    b: np.ndarray      # 投資の構成
    k: np.ndarray      # 資本係数 [年]
    delta: float       # 除却率 [1/年]
    y: np.ndarray      # 定常の一人当たり総産出(設備更新を含む) [十億$/年/百万人]
    threshold: np.ndarray  # 規模の経済が尽きる供給人口 [百万人]

    def steady(self, budget: float) -> np.ndarray:
        """設備総額を必要量の budget 倍もつ文明の一人当たり総産出。余剰・重複設備の更新需要も含む。"""
        return leontief_inverse(self.A + self.delta * budget * np.outer(self.b, self.k)) @ self.c


@lru_cache(maxsize=1)
def load_layers() -> LayerEconomy:
    t = np.load(PROCESSED / "wiod2014_JPN.npz")
    codes = [str(c) for c in t["codes"]]
    lookup = {c: s for s, cs in MAP.items() for c in cs}
    G = np.zeros((len(LAYERS), len(codes)))
    for j, c in enumerate(codes):
        G[LAYERS.index(lookup.get(c, "SERV")), j] = 1
    x = G @ t["x"] / 1e3
    A = coefficients(G @ (t["Zd"] + t["Zm"]) @ G.T / 1e3, x)
    F = G @ (t["Fd"] + t["Fm"]) / 1e3
    eco = load_economy()
    c, inv, k = np.maximum(F[:, :3].sum(1), 0) / eco.pop, np.maximum(F[:, 3], 0), G @ t["cap"] / 1e3 / x
    b = inv / inv.sum()
    y = leontief_inverse(A + eco.delta * np.outer(b, k)) @ c      # x = Ax + c + δ b kᵀx
    th = threshold_population("S1", living_standard=0.7)
    assumed = config.multicell_layers()["threshold_pop_assumed"]
    thr = np.array([assumed[i] if s not in SCALE_FROM else max(th[q] for q in SCALE_FROM[s]) for i, s in enumerate(LAYERS)], float)
    assert set(th) <= {*SECTORS}
    return LayerEconomy(A, c, b, k, eco.delta, y, thr)
