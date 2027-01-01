"""WIOD 2016 年版 NIOT / SEA の前処理。

出力(2014年, 名目 M USD):
  data/processed/wiod2014_<ISO3>.npz  : Zd, Zm (56x56), Fd, Fm (56x5), exp, x, emp(千人), cap(M USD)
  data/processed/country_sector.csv   : 国×部門の要約
元データは変更しない。
"""
from __future__ import annotations

import io
import json
import os
import zipfile
from concurrent.futures import ProcessPoolExecutor

import numpy as np
import pandas as pd

from shinagawa_rail.paths import PROCESSED, RAW

YEAR = 2014
FINAL = ["CONS_h", "CONS_np", "CONS_g", "GFCF", "INVEN"]


def _read_niot(args) -> tuple[str, dict]:
    iso, blob = args
    d = pd.read_excel(io.BytesIO(blob), sheet_name="National IO-tables", header=None, engine="calamine")
    head = [str(c).strip() for c in d.iloc[0]]
    d = d.iloc[2:].copy()
    d.columns = ["Year", "Code", "Desc", "Origin"] + head[4:]
    d["Year"] = pd.to_numeric(d["Year"], errors="coerce")
    d = d[d["Year"] == YEAR]
    d["Code"] = d["Code"].astype(str).str.strip()
    d["Origin"] = d["Origin"].astype(str).str.strip()
    codes = d.loc[d.Origin == "Domestic", "Code"].tolist()
    dom = d[d.Origin == "Domestic"].set_index("Code")
    imp = d[d.Origin == "Imports"].set_index("Code").loc[codes]
    f = lambda t, c: t[c].apply(pd.to_numeric, errors="coerce").fillna(0.0).to_numpy(float)
    return iso, dict(codes=np.array(codes), Zd=f(dom, codes), Zm=f(imp, codes), Fd=f(dom, FINAL),
                     Fm=f(imp, FINAL), exp=f(dom, ["EXP"])[:, 0], x=f(dom, ["GO"])[:, 0],
                     desc=dom["Desc"].astype(str).str.strip().to_numpy(str))


def _exchange() -> pd.Series:
    d = pd.read_excel(RAW / "wiod2016_exchange_rates.xlsx", sheet_name=None, header=None, engine="calamine")
    d = list(d.values())[-1]
    h = [str(c) for c in d.iloc[3]]
    b = d.iloc[4:].copy()
    b.columns = h
    return pd.to_numeric(b.set_index("Acronym")[f"_{YEAR}"], errors="coerce")


def _sea() -> pd.DataFrame:
    d = pd.read_excel(RAW / "wiod2016_sea.xlsx", sheet_name="DATA", engine="calamine")
    d.columns = [str(c).split(".")[0] for c in d.columns]
    d["code"] = d["code"].astype(str).str.strip().str.replace("-", "-", regex=False)
    d[str(YEAR)] = pd.to_numeric(d[str(YEAR)], errors="coerce").fillna(0.0)
    return d.pivot_table(index=["country", "code"], columns="variable", values=str(YEAR), aggfunc="first")


def population(year: int = YEAR) -> dict[str, float]:
    rows = json.loads((RAW / "wb_SP.POP.TOTL.json").read_text(encoding="utf-8"))[1]
    pop = {r["countryiso3code"]: r["value"] for r in rows if r["date"] == str(year) and r["value"]}
    # 世界銀行は台湾を収録しない → 欠損のまま(国際比較では除外)
    return pop


def run() -> pd.DataFrame:
    PROCESSED.mkdir(parents=True, exist_ok=True)
    z = zipfile.ZipFile(RAW / "wiod2016_niots.zip")
    jobs = [(n[:3], z.read(n)) for n in z.namelist() if n.endswith(".xlsx")]
    fx, sea, pop = _exchange(), _sea(), population()
    rows = []
    with ProcessPoolExecutor(max_workers=max(1, min(6, (os.cpu_count() or 2) // 2))) as ex:
        for iso, t in ex.map(_read_niot, jobs):
            s = sea.loc[iso].reindex(t["codes"]).fillna(0.0)
            t["emp"] = s["EMP"].to_numpy(float)
            rate = fx.get(iso, np.nan)
            t["cap"] = s["K"].to_numpy(float) * rate
            np.savez_compressed(PROCESSED / f"wiod{YEAR}_{iso}.npz", **t)
            imp = t["Zm"].sum(1) + t["Fm"].sum(1)
            for i, c in enumerate(t["codes"]):
                rows.append((iso, c, t["x"][i], t["exp"][i], imp[i], t["emp"][i], t["cap"][i], pop.get(iso)))
    df = pd.DataFrame(rows, columns=["iso", "code", "output_musd", "export_musd", "import_musd",
                                     "emp_k", "capital_musd", "population"])
    df.to_csv(PROCESSED / "country_sector.csv", index=False, encoding="utf-8")
    return df
