"""設定の読み込み。"""
from __future__ import annotations

from copy import deepcopy
from functools import cache

import yaml

from shinagawa_rail.paths import CONFIGS


@cache
def _load_cached(p):
    return yaml.safe_load(p.read_text(encoding="utf-8"))


def _load(p):
    return deepcopy(_load_cached(p))   # 呼び出し側の変更がキャッシュを汚さないようにする


def parameter_table() -> dict[str, dict]:
    return _load(CONFIGS / "parameters.yaml")


def parameters(**overrides) -> dict[str, float]:
    p = {k: float(v["value"]) for k, v in parameter_table().items()}
    unknown = set(overrides) - set(p)
    if unknown:
        raise KeyError(f"未定義のパラメータ: {sorted(unknown)}")
    return p | {k: float(v) for k, v in overrides.items()}


def baseline() -> dict:
    return _load(CONFIGS / "baseline.yaml")


def scenarios() -> dict[str, dict]:
    return _load(CONFIGS / "scenarios" / "scenarios.yaml")


def multicell_table() -> dict[str, dict]:
    """MCC-R1 のパラメータ表(層別の仮定を除く)。"""
    return {k: v for k, v in _load(CONFIGS / "multicell.yaml").items() if k != "layers"}


def multicell(**overrides) -> dict[str, float]:
    p = {k: float(v["value"]) for k, v in multicell_table().items()}
    unknown = set(overrides) - set(p)
    if unknown:
        raise KeyError(f"未定義のパラメータ: {sorted(unknown)}")
    return p | {k: float(v) for k, v in overrides.items()}


def multicell_layers() -> dict[str, list]:
    return {k: v["value"] for k, v in _load(CONFIGS / "multicell.yaml")["layers"].items()}
