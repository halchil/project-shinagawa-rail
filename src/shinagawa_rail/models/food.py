"""食料: 露地農地面積と人工光植物工場の必要電力をエネルギー保存から導く。"""
from __future__ import annotations

KCAL = 4184.0          # J
YEAR_S = 365.25 * 86400


def field_area(p) -> float:
    """一人当たり農地 [m2/人] = 供給熱量 / 農地生産力 × 畜産等増倍率。"""
    return p["food_supply"] / p["crop_yield"] * p["livestock_factor"]


def vertical_farm(p) -> dict[str, float]:
    """植物性食料を全量人工光で生産する場合の一人当たり [kW], 栽培面積, 敷地面積 [m2]。

    P_el = (食料エネルギー) / (光合成変換 * LED効率) * 空調倍率。
    露地と異なり畜産は含まない(食事構成の差があることに注意)。
    """
    food_w = p["food_supply"] * KCAL / 86400
    par_w = food_w / p["vf_photosynthesis"]
    canopy = par_w / p["vf_par"]
    return {"power_kw": par_w / p["vf_led"] * p["vf_hvac"] / 1e3, "canopy_m2": canopy,
            "land_m2": canopy / p["vf_layers"], "capex_k": canopy * p["vf_capex"]}
