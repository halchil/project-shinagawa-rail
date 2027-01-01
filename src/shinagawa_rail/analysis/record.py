"""実験結果の保存(設定・環境・データのハッシュを併記して追跡可能にする)。"""
from __future__ import annotations

import hashlib
import json
import platform
from datetime import UTC, datetime
from importlib.metadata import version
from pathlib import Path

import numpy as np

from shinagawa_rail.paths import CONFIGS, METADATA, RESULTS


def _clean(o):
    if isinstance(o, dict):
        return {str(k): _clean(v) for k, v in o.items()}
    if isinstance(o, (list, tuple, np.ndarray)):
        return [_clean(v) for v in o]
    if isinstance(o, (bool, np.bool_)):
        return bool(o)
    if isinstance(o, (int, np.integer)):
        return int(o)
    if isinstance(o, (float, np.floating)):
        return None if not np.isfinite(o) else float(f"{o:.6g}")
    return o


def save(exp_id: str, title: str, summary: dict, tables: dict, settings: dict, data_class: str) -> Path:
    d = RESULTS / exp_id
    d.mkdir(parents=True, exist_ok=True)
    for name, df in tables.items():
        df.to_csv(d / f"{name}.csv", index=False, encoding="utf-8", float_format="%.6g")
    (d / "summary.json").write_text(json.dumps(_clean(summary), ensure_ascii=False, indent=2), encoding="utf-8")
    cfg = {p.relative_to(CONFIGS).as_posix(): hashlib.sha256(p.read_bytes().replace(b"\r\n", b"\n")).hexdigest()[:16]
           for p in sorted(CONFIGS.rglob("*.yaml"))}
    data = {m.stem: json.loads(m.read_text(encoding="utf-8"))["sha256"][:16] for m in sorted(METADATA.glob("D*.json"))}
    meta = {"experiment": exp_id, "title": title, "data_class": data_class, "settings": settings,
            "run_at": datetime.now(UTC).isoformat(timespec="seconds"), "config_sha256": cfg,
            "data_sha256": data, "python": platform.python_version(), "os": platform.system(),
            "packages": {p: version(p) for p in ["numpy", "scipy", "pandas", "networkx", "shinagawa-rail"]}}
    (d / "run.json").write_text(json.dumps(_clean(meta), ensure_ascii=False, indent=2), encoding="utf-8")
    return d
