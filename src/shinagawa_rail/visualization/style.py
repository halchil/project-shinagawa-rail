"""論文用図の共通様式。各図に「概念図/実測データ/モデル計算」の区分と実験IDを刻印する。"""
from __future__ import annotations

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

from shinagawa_rail.paths import FIGURES  # noqa: E402

BLUE, ORANGE, AQUA, YELLOW, MAGENTA, GREEN, VIOLET, RED = (
    "#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac", "#008a17", "#6a4ce2", "#ec4647")
CAT = [BLUE, ORANGE, AQUA, YELLOW, MAGENTA, GREEN, VIOLET, RED]
INK, INK2, GRID, NEUTRAL = "#191919", "#666666", "#e4e4e4", "#c9c9c9"
SEQ = ["#cce3fd", "#9dc8f7", "#6aabf1", "#338ced", "#2370cd", "#1757ac", "#0e3d7e"]

plt.rcParams.update({
    "font.family": ["BIZ UDGothic", "Yu Gothic", "Meiryo", "DejaVu Sans"], "font.size": 9,
    "axes.edgecolor": INK2, "axes.labelcolor": INK, "text.color": INK, "xtick.color": INK2, "ytick.color": INK2,
    "axes.spines.top": False, "axes.spines.right": False, "axes.grid": True, "grid.color": GRID, "grid.linewidth": 0.6,
    "axes.axisbelow": True, "lines.linewidth": 2, "legend.frameon": False, "pdf.fonttype": 42, "svg.fonttype": "path",
    "svg.hashsalt": "shinagawa-rail", "axes.titlesize": 10, "axes.titlelocation": "left", "figure.constrained_layout.use": True})


def finish(fig, name: str, kind: str, src: str = ""):
    """kind: 概念図 | 実測データ | モデル計算 | 計算例"""
    fig.supxlabel(f"[{kind}] {src}", fontsize=7, color=INK2, x=0.995, ha="right")
    FIGURES.mkdir(parents=True, exist_ok=True)
    fig.savefig(FIGURES / f"{name}.svg", metadata={"Date": None})
    fig.savefig(FIGURES / f"{name}.pdf", metadata={"CreationDate": None})
    plt.close(fig)
