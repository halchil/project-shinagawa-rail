"""縮約統合モデル MVC-R1: 最小成立文明圏の混合整数線形計画。

単位: 人口[百万人] 金額[十億$/年] 労働[百万FTE] 電力[GW, 年平均] 面積[千km2] 岩石[十億t/年]
変数と制約の対応は docs/variables.md および論文 第6章の式番号を参照。
"""
from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp

from shinagawa_rail import config
from shinagawa_rail.models import food, heat
from shinagawa_rail.models.materials import CRUST
from shinagawa_rail.preprocessing.aggregate import AUTOMATABLE, SECTORS, TRADABLE, Economy, load_economy

BIG = 1e5
YEAR_S = 365.25 * 86400
MATERIALS = ["fe", "al", "cu", "p", "ag"]


@dataclass
class Solution:
    status: str                       # optimal | infeasible | error
    P: float = np.nan                 # 百万人
    A: float = np.nan                 # 千km2
    E: float = np.nan                 # 発電端電力 GW(年平均)
    D: float = np.nan                 # 財の輸入 / 財の国内総供給
    x: np.ndarray | None = None
    cap: np.ndarray | None = None
    make: np.ndarray | None = None
    detail: dict = field(default_factory=dict)


class Model:
    """変数の並びと疎な制約を組み立てる小さなビルダー。"""

    def __init__(self, p: dict, tech: dict, allow: dict, eco: Economy):
        self.p, self.tech, self.allow, self.eco = p, tech, allow, eco
        n = len(SECTORS)
        self.idx, pos = {}, 0
        for name, size in [("x", n), ("cap", n), ("D", n), ("X", n), ("z", n), ("P", 1), ("Pf", 1), ("Pv", 1),
                           ("inv", 1), ("auto", 1), ("G", 1), ("Gs", 1), ("Gf", 1), ("Gi", 1), ("nf", 1),
                           ("A", 1), ("R", 1), ("mimp", 5), ("zf", 1)]:
            self.idx[name] = slice(pos, pos + size)
            pos += size
        self.N = pos
        self.rows, self.lo, self.hi, self.tag = [], [], [], []
        self.lb, self.ub, self.integ = np.zeros(pos), np.full(pos, np.inf), np.zeros(pos)
        self._build()

    def add(self, tag, lo, hi, **coef):
        r = np.zeros(self.N)
        for k, v in coef.items():
            r[self.idx[k]] = r[self.idx[k]] + np.asarray(v, float)
        self.rows.append(r)
        self.lo.append(lo)
        self.hi.append(hi)
        self.tag.append(tag)

    def _build(self):
        p, e, n, I = self.p, self.eco, len(SECTORS), np.eye(len(SECTORS))
        fa, vf = food.field_area(p), food.vertical_farm(p)
        q = p["living_standard"]
        hs = SECTORS.index("HOUSE")
        k = e.k.copy()
        k[hs] *= 1 + p["stacking_capex"] * np.log2(p["stacking"])
        w = np.array([AUTOMATABLE[s] for s in SECTORS])
        self.k, self.w = k, w

        # (1) 財の収支: x + D - X - A x - c q P - b inv >= 0
        for i in range(n):
            self.add(f"goods:{SECTORS[i]}", 0, np.inf, x=I[i] - e.A[i], D=I[i], X=-I[i], P=-e.c[i] * q,
                     inv=-e.b[i])
        # (2) 設備能力と余裕: (1+r) x <= cap
        for i in range(n):
            self.add("capacity", -np.inf, 0, x=I[i] * (1 + p["reserve_margin"]), cap=-I[i])
        # (3) 最小規模と操業選択: cap >= kappa M z, cap <= BIG z
        for i, s in enumerate(SECTORS):
            if s in TRADABLE:
                self.add("min_scale", 0, np.inf, cap=I[i], z=-I[i] * p["scale_multiplier"] * e.M[i])
                self.add("switch", -np.inf, 0, cap=I[i], z=-I[i] * BIG)
        # 研究開発の最小要員 l_RND cap_RND >= N_K
        r = SECTORS.index("RND")
        self.add("knowledge", p["knowledge_staff"], np.inf, cap=I[r] * e.lab[r])
        # (4) 自動化された労働: auto = alpha Σ w l [(1-σ)x + σ cap/(1+r)]
        sg, al = p["fixed_share"], p["automation"]
        capn = 1 / (1 + p["reserve_margin"])      # 余裕設備には要員を割り当てない
        self.add("auto_def", 0, 0, auto=1, x=-al * w * e.lab * (1 - sg), cap=-al * w * e.lab * sg * capn)
        # (5) 労働: 必要労働 <= λP
        pv_kw = 1 / (p["pv_cf"] * (1 - p["storage_loss"]))   # kWp / 供給平均kW
        self.add("labour", -np.inf, 0, x=e.lab * (1 - sg), cap=e.lab * sg * capn, auto=-1,
                 nf=p["fusion_staff"] * p["fusion_unit"], Gs=pv_kw * 2e-5, Gi=2e-4,
                 R=p["rock_staff"] * 1e3 / 1e6, P=-p["employment_ratio"])
        # (6) 投資 = 全設備の除却補填
        pf = p["peak_factor"]
        inv_pv = pv_kw * p["pv_capex"] / p["pv_life"] + p["storage_hours"] * p["storage_capex"] / p["storage_life"]
        # 余裕設備(r)にも取得・更新費用を課す(無償の冗長性を認めない)
        self.add("investment", 0, 0, inv=1, cap=-e.delta * k, Gs=-inv_pv,
                 nf=-p["fusion_unit"] * p["fusion_capex"] / p["fusion_life"], Gi=-pf * p["fuel_capex"] / 30,
                 Pv=-vf["capex_k"] / 15, auto=-p["robot_capex"] / p["robot_life"], R=-p["rock_capex"] / 25)
        self.per = dict(fa=fa, vf=vf, pv_kw=pv_kw)
        # (7) 電力: G (1-loss) >= 需要
        ei, phi = p["energy_intensity"], p["electrification"]
        ex = ei * (e.elec + phi * e.fuel + p["feedstock_elec"] * e.feed)
        ehh = ei * q * (e.elec_hh + phi * e.fuel_hh)
        rock_gw = p["rock_energy"] * 1e18 / YEAR_S / 1e9   # GJ/t × 1e9 t → GW
        self.add("electricity", 0, np.inf, G=1 - p["grid_loss"], x=-ex, P=-ehh, Pv=-vf["power_kw"],
                 auto=-p["robot_power"], R=-rock_gw)
        self.add("supply_mix", 0, 0, G=1, Gs=-1, Gf=-1, Gi=-1)
        self.per |= dict(ex=ex, ehh=ehh, rock_gw=rock_gw)
        # (8) 核融合: 年間発電量と N-1 の最大需要
        self.add("fusion_energy", -np.inf, 0, Gf=1, nf=-p["fusion_unit"] * p["fusion_cf"])
        # 1基停止しても最大需要を賄う: (nf - zf) u >= pf Gf, zf は核融合採用の0-1変数
        self.add("fusion_peak", 0, np.inf, nf=p["fusion_unit"], Gf=-pf, zf=-p["fusion_unit"])
        self.add("fusion_switch", -np.inf, 0, Gf=1, zf=-BIG)
        # (9) 食料
        self.add("food", 0, 0, Pf=1, Pv=1, P=-1)
        # (10) 土地
        stk, m2 = p["stacking"], 1e-3                         # m2/人 × 百万人 = km2 → 千km2
        ind = np.array([p["land_industry"] if s in TRADABLE and s != "AGR" else 0 for s in SECTORS])
        urban = (p["land_home"] + p["land_public"] + p["land_road"]) / stk
        self.per |= dict(urban=urban, ind=ind * 1e-3 / stk)
        self.add("land", 0, np.inf, A=1 - p["nature_share"], Pf=-fa * m2, Pv=-vf["land_m2"] * m2, P=-urban * m2,
                 cap=-ind * 1e-3 / stk, Gs=-pv_kw * p["pv_land"] * m2,
                 nf=-p["fusion_land"] * p["fusion_unit"], R=-0.05)
        # (11) 水 [km3/年]
        self.add("water", 0, np.inf, A=p["runoff"] * p["runoff_use"], Pf=-fa * p["irrigation"] * m2,
                 P=-p["urban_water"] * (1 - p["water_reuse"]) * m2)
        # (12) 排熱: 非再生起源の熱 <= 許容排熱(折れ線下界)
        s, c = heat.chords(p["heat_dT"], p["heat_rad"], p["mix_height"], p["wind_speed"])
        for a, b in zip(s, c, strict=True):
            self.add("heat", -b, np.inf, A=a, Gf=-1 / p["fusion_eff_net"], Gi=-1 / p["fuel_eff"], P=-0.1)
        # (13) 物質: 一次原料 = 輸入 + 普通岩からの回収 [Mt/年]
        met = SECTORS.index("METAL")
        use = {"fe": (p["use_fe"] * 1e-3, None), "al": (None, p["use_al"]), "cu": (None, p["use_cu"]),
               "p": (None, p["use_p"]), "ag": (None, p["use_ag"])}
        for j, m in enumerate(MATERIALS):
            loss = 1 - p[f"recycle_{m}"]
            scale = 1e-3 if m == "ag" else 1.0                # 銀のみ kt/年 相当に換算して条件数を保つ
            coef = {"mimp": np.eye(5)[j], "R": CRUST[m] * p["rock_recovery"] * 1e3 / scale}
            if m == "fe":
                coef["x"] = -I[met] * loss * use[m][0]        # t/百万$ = Mt/十億$ × 1e3 (換算済み)
            else:
                coef["P"] = -loss * use[m][1] * 1e-3 * (1 if m == "p" else q) / scale
            self.add(f"material:{m}", 0, np.inf, **coef)
        # (14) 外部依存: Σ D <= d̄ Σ (D + x - X) (貿易財), 貿易収支均衡
        tr = np.array([s in TRADABLE for s in SECTORS], float)
        d = self.allow["goods"]
        if d < 1:
            self.add("import_cap", -np.inf, 0, D=tr * (1 - d), x=-tr * d, X=tr * d)
        fuel_cost = p["fuel_price"] / p["fuel_eff"] * YEAR_S / 1e9   # $/GJ × GW → 十億$/年
        self.add("trade_balance", 0, np.inf, X=tr, D=-tr, Gi=-fuel_cost)
        # 変数の上下限
        for name, ok in [("Gf", self.tech["fusion"]), ("nf", self.tech["fusion"]), ("Pv", self.tech["vertical_farm"]),
                         ("Gi", self.allow["fuel"]), ("mimp", self.allow["materials"])]:
            if not ok:
                self.ub[self.idx[name]] = 0
        self.ub[self.idx["zf"]] = 1
        nt = 1 - tr
        self.ub[self.idx["D"]] = np.where(nt > 0, 0, BIG if d > 0 else 0)
        self.ub[self.idx["X"]] = np.where(nt > 0, 0, BIG if (d > 0 or self.allow["fuel"]) else 0)
        self.ub[self.idx["z"]] = 1
        self.lb[self.idx["z"]] = nt if d > 0 else 1            # 非貿易財は常に国内供給
        if not np.isfinite(e.M).all():
            raise ValueError("最小規模が未観測の部門がある: 閾値を下げること")
        self.integ[self.idx["z"]] = 1
        self.integ[self.idx["nf"]] = 1
        self.integ[self.idx["zf"]] = 1

    def solve(self, objective: str = "P", limits: dict | None = None, relax=False, time_limit=20) -> Solution:
        """objective ∈ {P, A, E(=G), maxP}。limits: {"P": 上限, "A": 上限, "E": 上限, "P_fix": 値}"""
        c = np.zeros(self.N)
        if objective == "maxP":
            c[self.idx["P"]] = -1
        else:
            c[self.idx[{"E": "G"}.get(objective, objective)]] = 1
        lb, ub = self.lb.copy(), self.ub.copy()
        for name, v in (limits or {}).items():
            key = {"E": "G", "P_fix": "P"}.get(name, name)
            ub[self.idx[key]] = v
            if name == "P_fix":
                lb[self.idx[key]] = v
        res = milp(c, constraints=LinearConstraint(np.array(self.rows), self.lo, self.hi), bounds=Bounds(lb, ub),
                   integrality=np.zeros(self.N) if relax else self.integ,
                   options={"mip_rel_gap": 1e-4, "time_limit": time_limit})
        if res.x is None:
            return Solution("infeasible" if res.status == 2 else "error", detail={"message": res.message})
        v = {k: (res.x[s] if s.stop - s.start > 1 else float(res.x[s][0])) for k, s in self.idx.items()}
        M = np.array(self.rows)
        act, size = M @ res.x, np.abs(M) @ np.abs(res.x)
        lo, hi = np.array(self.lo), np.array(self.hi)
        # 有効制約: 端点に一致し、かつ活動がゼロの自明な等号ではないもの
        near = np.minimum(np.abs(act - lo), np.abs(act - hi)) < 1e-6 * (1 + size)
        bind = sorted({t for t, k, z, l, h in zip(self.tag, near, size, lo, hi, strict=True)
                       if k and z > 1e-6 and l != h})
        resid = float((np.maximum(lo - act, act - hi) / (1 + size)).max())
        tr = np.array([s in TRADABLE for s in SECTORS])
        sup = (v["D"] + v["x"] - v["X"])[tr].sum()
        return Solution("optimal", v["P"], v["A"], v["G"], v["D"][tr].sum() / sup if sup > 1e-9 else 0.0,
                        v["x"], v["cap"], v["z"], {**v, "binding": bind, "resid": resid})

    def breakdown(self, s: Solution) -> list[tuple[str, str, float]]:
        """土地 [千km2] と電力 [GW] の内訳。それぞれの和は A および G に一致する(テストで確認)。"""
        d, p, r = s.detail, self.p, self.per
        land = {"農地(露地)": d["Pf"] * r["fa"] * 1e-3, "植物工場": d["Pv"] * r["vf"]["land_m2"] * 1e-3,
                "都市・道路": s.P * r["urban"] * 1e-3, "工業": float(r["ind"] @ s.cap),
                "太陽光": d["Gs"] * r["pv_kw"] * p["pv_land"] * 1e-3,
                "核融合": d["nf"] * p["fusion_land"] * p["fusion_unit"], "採掘": d["R"] * 0.05,
                "自然環境(留保)": s.A * p["nature_share"]}
        land["集水のための余剰地"] = s.A - sum(land.values())
        el = {"産業": float(r["ex"] @ s.x), "家計": s.P * r["ehh"], "植物工場": d["Pv"] * r["vf"]["power_kw"],
              "ロボット・AI": d["auto"] * p["robot_power"], "低品位資源回収": d["R"] * r["rock_gw"]}
        el["送電損失等"] = s.E - sum(el.values())
        return [("land", k, v) for k, v in land.items()] + [("power", k, v) for k, v in el.items()]


def build(scenario: str | dict = "S1", eco: Economy | None = None, **overrides) -> Model:
    sc = config.scenarios()[scenario] if isinstance(scenario, str) else scenario
    eco = eco or load_economy()
    allow = dict(sc["allow"])
    if allow["goods"] == "observed":
        tr = np.array([s in TRADABLE for s in SECTORS])
        allow["goods"] = float(eco.imp[tr].sum() / (eco.imp + eco.x - eco.exp)[tr].sum())
    if "goods_cap" in overrides:
        allow["goods"] = overrides.pop("goods_cap")
    p = config.parameters(**{**sc["params"], **overrides})
    return Model(p, sc["tech"], allow, eco)


def solve_lexicographic(m: Model, order=("P", "A", "E")) -> Solution:
    """第一目的を最小化し、その値を(1e-4の余裕で)保って次の目的を最小化する。"""
    lim: dict = {}
    sol = None
    for o in order:
        s = m.solve(o, lim)
        if s.status != "optimal":
            return sol if sol is not None else s
        sol = s
        lim[o] = {"P": s.P, "A": s.A, "E": s.E}[o] * (1 + 1e-4) + 1e-9
    return sol
