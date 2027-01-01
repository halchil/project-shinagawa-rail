"""出力先。"""
import pathlib

OUT = pathlib.Path(__file__).resolve().parents[1]/"results"
OUT.mkdir(exist_ok=True)
