"""図。results/*.json から作る。"""
import json
import pathlib

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from core import BG, OUT, dS

FIG = pathlib.Path(__file__).resolve().parents[1]/"figures"
J = lambda n: json.loads((OUT/f"{n}.json").read_text(encoding="utf8"))
C = ["#257de0", "#f47230", "#00b894"]
INK, MUT, GRID = "#191919", "#666666", "#e7e7e7"
plt.rcParams.update({"font.family": ["Yu Gothic", "Meiryo", "DejaVu Sans"], "mathtext.fontset": "dejavusans", "pdf.fonttype": 42,
                     "font.size": 9, "axes.edgecolor": MUT, "axes.labelcolor": INK, "text.color": INK, "xtick.color": MUT,
                     "ytick.color": MUT, "axes.grid": True, "grid.color": GRID, "grid.linewidth": .7, "axes.spines.top": False,
                     "axes.spines.right": False, "axes.axisbelow": True, "lines.linewidth": 1.8, "legend.frameon": False,
                     "axes.unicode_minus": False, "axes.titlesize": 9.5, "axes.titlelocation": "left"})


def save(fig, n):
    for e in ("pdf", "png"):
        fig.savefig(FIG/f"{n}.{e}", dpi=170, bbox_inches="tight")
    plt.close(fig)


def two():
    return plt.subplots(1, 2, figsize=(7.4, 3.0), gridspec_kw=dict(wspace=.36))


def fig1():
    bg = BG(".3", ".4")
    fig, (x, y) = two()
    s = np.linspace(-.3, .3, 13)
    x.plot(s, [dS(bg, {"N": (1, 0, 0)}, t) if t else 0 for t in s], "o", color=C[0], ms=6, mec="white", mew=1.2, label="有限の作用差")
    x.plot(s, -2*float(bg.PN)*s, color=C[0], lw=1.2, label=r"$-2sP_N$")
    x.set(xlabel=r"振幅 $s$", ylabel=r"$\Delta S/M$", title=r"(a) $N\to N+s\eta$:厳密に一次")
    x.legend(fontsize=8)
    d = [r for r in J("logdiv") if r["alpha"] == ".3" and r["lam"] == ".4" and r["value0"] == 1]
    dec = np.arange(3, 8)
    for r, c, t in zip(d, C, ("$s=+0.05$", "$s=-0.05$")):
        y.plot(dec, np.cumsum(r["per_log"])*np.log(10), "o-", color=c, ms=6, mec="white", mew=1.2, label=t)
    y.plot(dec, d[0]["predicted"]*np.log(10)*(dec - 2), color=MUT, lw=1, ls=":", label=r"解析値 $2C\rho'(0)^2\ln(1/\rho)$")
    y.set(xlabel=r"切り取り幅 $-\log_{10}(\rho/M)$", ylabel=r"$[\Delta S_\rho-\Delta S_{10^{-2}}]/s^2$", title=r"(b) $\rho'(0)\ne0$:対数発散")
    y.legend(fontsize=8, loc="upper left")
    save(fig, "fig1_difference")


def fig2():
    d = J("limits")
    fig, (x, y) = two()
    for r_, ax, t in (("I", x, "(a) 正則化 I"), ("II", y, "(b) 正則化 II")):
        for s, c in ((1e-1, C[1]), (1e-2, C[2]), (0, C[0])):
            q = [r for r in d["table"] if r["reg"] == r_ and r["s"] == s]
            ax.plot([r["eps"] for r in q], [r["value"] for r in q], "o-", color=c, ms=6, mec="white", mew=1.2,
                    label=r"$s\to0$ が先" if s == 0 else f"$s={s}$")
        ax.axhline(d["I_formal"], color=MUT, lw=1, ls=":")
        ax.set(xscale="log", xlabel=r"正則化幅 $\varepsilon$", ylabel=r"$\Delta S_\varepsilon/s$", title=t, ylim=(-6.2, 4))
        ax.invert_xaxis()
        ax.legend(fontsize=8, loc="upper left")
    save(fig, "fig2_limits")


if __name__ == "__main__":
    FIG.mkdir(exist_ok=True)
    fig1()
    fig2()
