"""World Bank WDI の JSON を整形する。欠損は補完せず、最新の非欠損年を年とともに記録する。"""
from __future__ import annotations

import json

import pandas as pd

from shinagawa_rail.ingestion.download import WB_INDICATORS
from shinagawa_rail.paths import PROCESSED, RAW


def run() -> pd.DataFrame:
    rows = []
    for code, label in WB_INDICATORS.items():
        for r in json.loads((RAW / f"wb_{code}.json").read_text(encoding="utf-8"))[1]:
            if r["value"] is not None and r["countryiso3code"]:
                rows.append((r["countryiso3code"], code, label, int(r["date"]), float(r["value"])))
    df = pd.DataFrame(rows, columns=["iso", "indicator", "label", "year", "value"])
    jp = df[df.iso == "JPN"].sort_values("year").groupby("indicator").tail(1)
    jp14 = df[(df.iso == "JPN") & (df.year == 2014)][["indicator", "value"]].rename(columns={"value": "value_2014"})
    out = jp.merge(jp14, on="indicator", how="left")
    out.to_csv(PROCESSED / "japan_wdi.csv", index=False, encoding="utf-8")
    return out
