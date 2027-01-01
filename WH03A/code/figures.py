"""図。計算値と、原著 Fig.5 の標本。"""
import csv
import pathlib

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import mpmath as mp
import numpy as np

import model as m
from derive_paths import OUT
from fig5 import profile

FIG = pathlib.Path(__file__).resolve().parents[1]/"figures"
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
    return plt.subplots(1, 2, figsize=(7.4, 3.0), gridspec_kw=dict(wspace=.34))


def fig1():
    fig, (x, y) = two()
    l = np.linspace(-5, 5, 801)
    fr, r = profile(.3, l)
    q = [t for t in csv.DictReader(open(OUT/"fig5_sampled.csv", encoding="utf8")) if float(t["alpha_over_r02"]) == .3]
    x.plot(l, fr, color=C[0], label=r"$d\phi/dr$ を $r(\ell)$ で評価")
    x.plot(l, l/r*fr, color=C[1], ls=(0, (5, 2)), label=r"$d\phi/d\ell=(\ell/r)\,d\phi/dr$")
    x.plot([float(t["l_over_r0"]) for t in q], [float(t["fig5b"]) for t in q], "o", color=C[2], ms=7, mec="white", mew=1.5, label="原著 Fig.5(b) の標本")
    x.set(xlabel=r"$\ell/r_0$", ylabel=r"$r_0\phi'$", title=r"(a) 原著の $\phi'(l)$ ($\lambda=0.2,\ \alpha/r_0^2=0.3$)", ylim=(-.27, .2))
    x.legend(loc="upper left", fontsize=7.5)
    bg = m.BG(".3", ".4")
    L = np.linspace(0, 2, 81)
    f = np.array([float(mp.quad(lambda t: t/mp.sqrt(bg.r0**2 + t*t)*bg.phi_r(mp.sqrt(bg.r0**2 + t*t)), [0, v])) for v in L])
    y.plot(np.r_[-L[::-1], L], np.r_[f[::-1], f], color=C[0])
    y.plot(-L[::-1], -f[::-1], color=C[1])
    y.plot([-2, 2], [-2*float(bg.phi_r(bg.r0)), 2*float(bg.phi_r(bg.r0))], color=C[2], ls=(0, (5, 2)))
    y.text(-1.95, float(f[-1]) - .075, "E1 偶", color=INK)
    y.text(-1.95, .015, r"E2 奇 ($\ell|\ell|$)", color=INK)
    y.text(-.95, .27, r"一次項 $\phi_1\ell$", color=INK)
    y.set(xlabel=r"$\ell/M$", ylabel=r"$\phi(\ell)-\phi(0)$", title=r"(b) 三つの場 ($\alpha=0.3M^2,\ \lambda=0.4$)")
    save(fig, "fig1_profile")


def fig2():
    bg = m.BG(".3", ".4")
    fig, (x, y) = two()
    l = np.linspace(.02, 8, 300)
    x.plot(-l, [float(bg.E2N(v)) for v in l], color=C[1], label="E2(閉形式)")
    pts = [r for r in csv.DictReader(open(OUT/"residual_dps60.csv", encoding="utf8")) if r["alpha"] == "0.3" and r["lam"] == "0.4" and r["eq"] == "N"]
    s = [r for r in pts if r["case"] == "E2_left"]
    x.plot([float(r["l"]) for r in s], [float(r["residual"]) for r in s], "o", color=C[1], ms=7, mec="white", mew=1.5, label="E2(作用から60桁)")
    s = [r for r in pts if r["case"] in ("right", "E1_left")]
    x.plot([float(r["l"]) for r in s], [float(r["residual"]) for r in s], "s", color=C[0], ms=6, mec="white", mew=1.5, label="E1 と右側の解")
    x.axvline(-2.0329, color=MUT, lw=1, ls=":")
    x.text(-2.2, .002, r"$-\ell_*$", color=MUT, ha="right")
    x.set(xlabel=r"$\ell/M$", ylabel=r"$E_N$", title=r"(a) $N$ の方程式の残差")
    x.set_ylim(-.005, .135)
    x.legend(loc="upper right", fontsize=7.5)
    for i, a in enumerate((".1", ".5", ".95")):
        L = np.linspace(.02, .98, 97)
        v = []
        for t in L:
            t = mp.mpf(t)
            b = m.BG(mp.mpf(a)/(t*(2 - t))**3, t)
            u, S = b.u(b.r0), b.S(b.r0)
            v.append(float((3*(1 + u) - (1 - u)*S)/u))
        y.plot(L, v, color=C[i], label=r"$\alpha/\alpha_{\max}=$" + a)
    y.axhline(6, color=MUT, lw=1.2, ls=(0, (5, 3)))
    y.text(.62, 5.3, "証明した下限 6", color=MUT, fontsize=8)
    y.set(xlabel=r"$\lambda$", ylabel=r"$[3(1+u)-(1-u)S]/u$", title="(b) 喉での因子は許容域で常に正", yscale="log", ylim=(5, 200))
    y.legend(loc="upper left", fontsize=7.5)
    save(fig, "fig2_residual")


if __name__ == "__main__":
    FIG.mkdir(exist_ok=True)
    fig1()
    fig2()
