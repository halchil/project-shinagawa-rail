"""WIOD 2013 年版 環境勘定(2009年)から日本の産業別エネルギー使用を抽出する。単位 TJ。"""
from __future__ import annotations

import io
import zipfile

import pandas as pd

from shinagawa_rail.paths import PROCESSED, RAW


def run() -> pd.DataFrame:
    outer = zipfile.ZipFile(RAW / "wiod2013_environmental_accounts.zip")
    inner = zipfile.ZipFile(io.BytesIO(outer.read("EU_may12.zip")))
    d = pd.read_excel(io.BytesIO(inner.read("JPN_EU_May12.xls")), sheet_name="2009", header=None,
                      engine="calamine")
    cols = ["desc", "code"] + [str(c) for c in d.iloc[0, 2:]]
    d = d.iloc[1:].copy()
    d.columns = cols
    d = d[d["code"].notna()].set_index("code")
    num = d.drop(columns="desc").apply(pd.to_numeric, errors="coerce").fillna(0.0)
    num.insert(0, "desc", d["desc"])
    num.to_csv(PROCESSED / "japan_energy_2009_tj.csv", encoding="utf-8")
    return num
