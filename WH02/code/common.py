"""共通の物理定数、出力先、保存関数。長さは m、時間は s、年はユリウス年。"""
import csv
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
RES = ROOT / "results"
FIG = ROOT / "figures"
C = 299792458.0
G = 6.67430e-11
HBAR = 1.054571817e-34
EV = 1.602176634e-19
YR = 365.25 * 86400.0
LY = C * YR
KAPPA = 8 * 3.141592653589793 * G / C**4  # Einstein 方程式の係数 G_ab = KAPPA T_ab
MSUN = 1.98847e30
D_LY = 10.0  # 外部距離(光年)
GW_LO, GW_HI = -3e-15, 7e-16  # (v_GW - v_EM)/v_EM の範囲。Abbott et al. 2017, 式(1)
D_GW_MPC = 26.0  # 同論文が用いた距離の下限


def save(name, values):
    RES.mkdir(exist_ok=True)
    (RES / f"{name}.json").write_text(json.dumps(values, ensure_ascii=False, indent=1), encoding="utf-8")


def load(name):
    return json.loads((RES / f"{name}.json").read_text(encoding="utf-8"))


def table(name, header, rows):
    RES.mkdir(exist_ok=True)
    with open(RES / f"{name}.csv", "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(header)
        w.writerows(rows)
