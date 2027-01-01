"""WIOD 56部門 → 縮約モデル20部門への集約と、係数の算出。

鉱業 B・石油精製 C19・電気ガス D35 はエネルギー/物質モジュールで物理量として扱うため、
金額ベースの産業部門から除外する(二重計上の防止)。
"""
from __future__ import annotations

from dataclasses import dataclass
from functools import lru_cache

import numpy as np
import pandas as pd

from shinagawa_rail.config import baseline
from shinagawa_rail.models.input_output import coefficients
from shinagawa_rail.paths import PROCESSED

GROUPS: dict[str, list[str]] = {
    "AGR": ["A01", "A02", "A03"], "FOOD": ["C10-C12"],
    "LIGHT": ["C13-C15", "C16", "C17", "C18", "C31_C32"], "CHEM": ["C20", "C21", "C22"],
    "MINR": ["C23"], "METAL": ["C24", "C25"], "ELEC": ["C26"],
    "MACH": ["C27", "C28", "C29", "C30", "C33"], "WATER": ["E36", "E37-E39"], "CONST": ["F"],
    "TRADE": ["G45", "G46", "G47"], "TRANS": ["H49", "H50", "H51", "H52", "H53"],
    "ICT": ["J58", "J59_J60", "J61", "J62_J63"], "FIN": ["K64", "K65", "K66"], "HOUSE": ["L68"],
    "BIZ": ["M69_M70", "M71", "M73", "M74_M75", "N"], "RND": ["M72"], "GOV": ["O84"],
    "EDU": ["P85"], "HEALTH": ["Q"], "OTHER": ["I", "R_S", "T", "U"],
}
NAMES_JA = dict(AGR="農林水産", FOOD="食品", LIGHT="軽工業", CHEM="化学・医薬", MINR="窯業土石", METAL="金属",
                ELEC="電子・光学", MACH="機械・輸送機", WATER="水・廃棄物", CONST="建設", TRADE="商業", TRANS="運輸",
                ICT="情報通信", FIN="金融", HOUSE="不動産・住宅", BIZ="事業サービス", RND="研究開発", GOV="行政",
                EDU="教育", HEALTH="医療福祉", OTHER="その他サービス")
EXCLUDED = ["B", "C19", "D35"]
TRADABLE = ["AGR", "FOOD", "LIGHT", "CHEM", "MINR", "METAL", "ELEC", "MACH"]
SECTORS = list(GROUPS)
# 自動化の技術的上限割合(本研究の仮定, 根拠区分C, Level 5)
AUTOMATABLE = dict(AGR=.8, FOOD=.9, LIGHT=.9, CHEM=.9, MINR=.9, METAL=.9, ELEC=.9, MACH=.9, WATER=.7, CONST=.6,
                   TRADE=.7, TRANS=.8, ICT=.5, FIN=.6, HOUSE=.5, BIZ=.6, RND=.3, GOV=.4, EDU=.3, HEALTH=.35, OTHER=.5)
# WIOD 2013年版(NACE1) → 縮約部門
ENERGY_MAP = {"secAtB": "AGR", "sec15t16": "FOOD", "sec17t18": "LIGHT", "sec19": "LIGHT", "sec20": "LIGHT",
              "sec21t22": "LIGHT", "sec24": "CHEM", "sec25": "CHEM", "sec26": "MINR", "sec27t28": "METAL",
              "sec29": "MACH", "sec30t33": "ELEC", "sec34t35": "MACH", "sec36t37": "LIGHT", "secF": "CONST",
              "sec50": "TRADE", "sec51": "TRADE", "sec52": "TRADE", "secH": "OTHER", "sec60": "TRANS",
              "sec61": "TRANS", "sec62": "TRANS", "sec63": "TRANS", "sec64": "ICT", "secJ": "FIN",
              "sec70": "HOUSE", "sec71t74": "BIZ", "secL": "GOV", "secM": "EDU", "secN": "HEALTH",
              "secO": "OTHER"}


@dataclass(frozen=True)
class Economy:
    """金額は十億ドル(2014年名目), 労働は百万FTE, 人口は百万人。"""
    A: np.ndarray        # 投入係数(国産+輸入)
    c: np.ndarray        # 一人当たり最終消費 [k$/人/年]
    b: np.ndarray        # 投資の部門構成
    k: np.ndarray        # 資本係数 [年]
    delta: float         # 除却率 [1/年]
    lab: np.ndarray      # 労働係数 [百万FTE/十億$]
    elec: np.ndarray     # 電力原単位 [GW/十億$/年]
    fuel: np.ndarray     # 燃料原単位 [GW/十億$/年]
    feed: np.ndarray     # 原料用ナフサ [GW/十億$/年]
    elec_hh: float       # 家計電力 [kW/人]
    fuel_hh: float
    x: np.ndarray        # 2014年産出
    exp: np.ndarray
    imp: np.ndarray
    emp: np.ndarray
    pop: float
    energy_emp: float    # 除外部門の就業者
    M: np.ndarray        # 観測された最小複合体規模 E_s [十億$/年]
    M_country: tuple


TJ_TO_GW = 1e12 / (365.25 * 86400) / 1e9


def _agg(codes):
    g = np.zeros((len(SECTORS), len(codes)))
    for i, s in enumerate(SECTORS):
        for c in GROUPS[s]:
            g[i, codes.index(c)] = 1
    return g


def observed_scale(threshold: float) -> tuple[np.ndarray, tuple]:
    """国内供給率 ≥ threshold の国のうち、当該部門の産出額が最小の国の産出額。

    「その規模で概ね自給している国が存在する」ことを示す経験値であり、真の最小規模ではない。
    残る輸入分の品目多様性を含まない点で過小、最小化を目的としない国の値である点で過大になりうる。
    """
    d = pd.read_csv(PROCESSED / "country_sector.csv")
    inv = {c: s for s in TRADABLE for c in GROUPS[s]}
    g = d.assign(s=d.code.map(inv)).dropna(subset=["s"]).groupby(["iso", "s"])[
        ["output_musd", "export_musd", "import_musd"]].sum().reset_index()
    dom = g.output_musd - g.export_musd
    g["share"] = dom / (dom + g.import_musd)
    M, who = np.zeros(len(SECTORS)), [""] * len(SECTORS)
    for s in TRADABLE:
        q = g[(g.s == s) & (g.share >= threshold)].sort_values("output_musd")
        if len(q):
            M[SECTORS.index(s)] = q.output_musd.iloc[0] / 1e3
            who[SECTORS.index(s)] = q.iso.iloc[0]
        else:
            M[SECTORS.index(s)] = np.inf
    return M, tuple(who)


@lru_cache(maxsize=4)
def load_economy(iso: str = "JPN") -> Economy:
    cfg = baseline()
    t = np.load(PROCESSED / f"wiod{cfg['reference_year']}_{iso}.npz")
    codes = [str(c) for c in t["codes"]]
    G = _agg(codes)
    Z = G @ (t["Zd"] + t["Zm"]) @ G.T / 1e3
    F = G @ (t["Fd"] + t["Fm"]) / 1e3
    x, exp = G @ t["x"] / 1e3, G @ t["exp"] / 1e3
    imp = G @ (t["Zm"].sum(1) + t["Fm"].sum(1)) / 1e3
    emp, cap = G @ t["emp"] / 1e3, G @ t["cap"] / 1e3
    pop = float(pd.read_csv(PROCESSED / "country_sector.csv").query("iso==@iso").population.iloc[0]) / 1e6
    gfcf = F[:, 3]
    allcap, allinv = t["cap"].sum() / 1e3, (t["Fd"] + t["Fm"])[:, 3].sum() / 1e3
    e = pd.read_csv(PROCESSED / "japan_energy_2009_tj.csv", index_col=0)
    num = e.drop(columns=["desc", "TOTAL"])
    el = num["ELECTR"] + num["HEATPROD"]
    fu = num.drop(columns=["ELECTR", "HEATPROD", "CRUDE", "NAPHTA", "LOSS"]).sum(axis=1)
    ev, fv, nv = np.zeros(len(SECTORS)), np.zeros(len(SECTORS)), np.zeros(len(SECTORS))
    for c, s in ENERGY_MAP.items():
        i = SECTORS.index(s)
        ev[i] += el[c] * TJ_TO_GW
        fv[i] += fu[c] * TJ_TO_GW
        nv[i] += num.loc[c, "NAPHTA"] * TJ_TO_GW
    M, who = observed_scale(cfg["self_sufficiency_threshold"])
    exc = [codes.index(c) for c in EXCLUDED]
    return Economy(A=coefficients(Z, x), c=F[:, :3].sum(1) / pop, b=gfcf / gfcf.sum(), k=cap / x,
                   delta=allinv / allcap, lab=emp / x, elec=ev / x, fuel=fv / x, feed=nv / x,
                   elec_hh=float(el["FC_HH"] * TJ_TO_GW / pop), fuel_hh=float(fu["FC_HH"] * TJ_TO_GW / pop),
                   x=x, exp=exp, imp=imp, emp=emp, pop=pop, energy_emp=t["emp"][exc].sum() / 1e3,
                   M=M, M_country=who)
