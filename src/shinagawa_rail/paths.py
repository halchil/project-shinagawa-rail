"""リポジトリ内パスの一元管理。"""
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
RAW = ROOT / "data" / "raw"
PROCESSED = ROOT / "data" / "processed"
METADATA = ROOT / "data" / "metadata"
CONFIGS = ROOT / "configs"
RESULTS = ROOT / "results"
PAPER = ROOT / "papers" / "000_minimum_viable_civilization"
FIGURES = PAPER / "figures"
