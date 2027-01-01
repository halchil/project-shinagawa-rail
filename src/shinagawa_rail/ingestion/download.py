"""公開データの取得。

元データは data/raw/ に保存し、以後書き換えない。取得日時・SHA-256・ライセンスを
data/metadata/*.json に記録する。要求には個人情報を含まない汎用 User-Agent を用いる。
"""
from __future__ import annotations

import hashlib
import json
import urllib.request
from datetime import UTC, datetime
from pathlib import Path

from shinagawa_rail.paths import METADATA, RAW

UA = {"User-Agent": "python-urllib research-data-fetcher"}
CC_BY = "CC BY 4.0"
DV = "https://dataverse.nl/api/access/datafile/"

# World Bank WDI 指標
WB_INDICATORS = {
    "SP.POP.TOTL": "総人口 [人]",
    "AG.LND.TOTL.K2": "陸地面積 [km2]",
    "AG.LND.ARBL.HA": "耕地面積 [ha]",
    "AG.LND.FRST.K2": "森林面積 [km2]",
    "EG.USE.PCAP.KG.OE": "一人当たりエネルギー使用量 [kgoe/人]",
    "EG.USE.ELEC.KH.PC": "一人当たり電力消費量 [kWh/人]",
    "EG.IMP.CONS.ZS": "エネルギー純輸入比率 [% of use]",
    "ER.H2O.FWTL.K3": "年間淡水取水量 [10^9 m3]",
    "ER.H2O.INTR.K3": "域内再生可能淡水資源 [10^9 m3]",
    "SP.DYN.TFRT.IN": "合計特殊出生率 [人/女性]",
    "SP.POP.1564.TO.ZS": "15-64歳人口比率 [%]",
}

SOURCES = [
    dict(id="D001", file="wiod2016_niots.zip", url=DV + "199099", license=CC_BY,
         title="WIOD 2016 Release: National Input-Output Tables", doi="10.34894/PJ2M1C"),
    dict(id="D002", file="wiod2016_sea.xlsx", url=DV + "199095", license=CC_BY,
         title="WIOD 2016 Release: Socio-Economic Accounts", doi="10.34894/PJ2M1C"),
    dict(id="D003", file="wiod2016_exchange_rates.xlsx", url=DV + "199097", license=CC_BY,
         title="WIOD 2016 Release: Exchange Rates", doi="10.34894/PJ2M1C"),
    dict(id="D004", file="wiod2013_environmental_accounts.zip", url=DV + "199110", license=CC_BY,
         title="WIOD 2013 Release: Environmental Accounts", doi="10.34894/XDTAUZ"),
] + [
    dict(id=f"D{10 + i:03d}", file=f"wb_{code}.json", license=CC_BY,
         url=f"https://api.worldbank.org/v2/country/all/indicator/{code}?format=json&date=2000:2024&per_page=20000",
         title=f"World Bank WDI: {code} {label}", doi="")
    for i, (code, label) in enumerate(WB_INDICATORS.items())
]


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def fetch(src: dict, force: bool = False) -> dict:
    """1件取得する。既存ファイルは上書きしない(force=True の場合を除く)。"""
    out, meta = RAW / src["file"], METADATA / f"{src['id']}.json"
    if out.exists() and meta.exists() and not force:
        return json.loads(meta.read_text(encoding="utf-8"))
    RAW.mkdir(parents=True, exist_ok=True)
    tmp = out.with_suffix(out.suffix + ".part")
    req = urllib.request.Request(src["url"], headers=UA)
    with urllib.request.urlopen(req, timeout=600) as r, tmp.open("wb") as f:
        while chunk := r.read(1 << 20):
            f.write(chunk)
    tmp.replace(out)
    rec = {**src, "retrieved_at": datetime.now(UTC).isoformat(timespec="seconds"),
           "bytes": out.stat().st_size, "sha256": sha256(out)}
    METADATA.mkdir(parents=True, exist_ok=True)
    meta.write_text(json.dumps(rec, ensure_ascii=False, indent=2), encoding="utf-8")
    return rec
