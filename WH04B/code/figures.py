"""図。results/*.json から作る。"""
import json

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from bg import OUT

FIG = OUT.parent/"figures"
FIG.mkdir(exist_ok=True)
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


two = lambda: plt.subplots(1, 2, figsize=(7.4, 3.0), gridspec_kw=dict(wspace=.34))


def fig1():
    p = np.array(J("param")["rows"])
    fig, (x, y) = two()
    lam, q = np.unique(p[:, 0]), np.unique(p[:, 1])
    g = lambda i: p[:, i].reshape(len(lam), len(q)).T
    x.set_facecolor("#f9d9c8")
    x.contourf(lam, q, g(2), levels=[0, 9], colors=["#fff3c4"])
    x.contourf(lam, q, np.minimum(g(2), g(4) - 3), levels=[0, 9], colors=["#cfe3fa"])
    x.plot([.4], [.3*(.4*1.6)**3], "o", color=INK, ms=5)
    x.annotate("基準値", (.4, .3*(.4*1.6)**3), xytext=(6, 5), textcoords="offset points", fontsize=8)
    x.text(.12, .5, "$a_4,b_4>0$\nが可能", color="#174f8f", fontsize=9)
    x.text(.66, .35, "不可能\n(光球が\n喉の外に出る)", color="#9c4310", fontsize=9)
    x.set(xlabel=r"$\lambda$", ylabel=r"$\alpha/\alpha_{\max}$", title="(a) 計量だけで決まる必要条件")
    x.grid(False)
    f = J("fold")["pairs"]
    X = [-r["X"] for r in f]
    y.loglog(X, [r["a4_in"] for r in f], "o-", color=C[1], ms=5, mec="white", label="喉側の半径")
    y.loglog(X, [r["a4_out"] for r in f], "s-", color=C[0], ms=5, mec="white", label="遠方側の半径")
    y.set(xlabel=r"$-X$(E1、$M=1$)", ylabel=r"方程式が要求する $a_4/c$", title="(b) 同じ $X$ に二つの値")
    y.legend(fontsize=8)
    save(fig, "fig1_obstruction")


def fig2():
    c = np.array(J("candC")["profile"])
    fig, (x, y) = two()
    for i, (n, co) in enumerate((("$a_4$", C[0]), ("$b_4$", C[1]))):
        x.plot(c[:, 0], c[:, 2 + i], color=co, label=n)
    x.set_xscale("symlog", linthresh=.5)
    x.set(xlabel=r"$\ell/M$", title=r"(a) 候補C:$a_4,b_4$ は $X$ だけの関数", xlim=(0, 300), ylim=(0, 1.5))
    x.legend()
    d = J("candD_1")["rows"]
    l = [r["l"] for r in d]
    y.plot(l, [1]*len(l), color=C[0], label="$a_4$")
    y.plot(l, [r["b4"] for r in d], color=C[1], label="$b_4$")
    y.plot(l, [r["B1"] for r in d], color=C[2], ls="--", label=r"$B_1$")
    y.set_xscale("symlog", linthresh=.5)
    y.set(xlabel=r"$\ell/M$", title="(b) 候補D($L=3M$, $m=0.1M^2$)", xlim=(0, 300), ylim=(-.3, 1.2))
    y.legend()
    for z in (x, y):
        z.set_xticks([0, 1, 10, 100], ["0", "1", "10", "100"])
        z.minorticks_off()
    save(fig, "fig2_candidates")


def fig3():
    d = [r for r in J("candD_1")["rows"] if r["l"]]
    fig, (x, y) = two()
    l = [r["l"] for r in d]
    for key, i, co, ls, n in (("cr2", 1, C[1], "-", "動径:テンソル"), ("cr2", 0, C[0], "-", "動径:スカラー"), ("ca2", 1, C[2], "-", "角度:大きい方"), ("ca2", 0, C[2], "--", "角度:小さい方")):
        x.loglog(l, [r[key][i] for r in d], color=co, ls=ls, label=n)
    x.axhline(1, color=MUT, lw=.8)
    x.set(xlabel=r"$\ell/M$", ylabel=r"$c^2$(計量の光速=1)", title="(a) 候補D:高周波の速さ")
    x.legend(fontsize=7.5)
    names = [".3_.4_1_0.1", ".3_.4_3_0.1", ".3_.4_10_0.1", ".05_.2_3_0.1"]
    lab = ["$L=1$", "$L=3$", "$L=10$", "$L=3$\n(別の計量)"]
    for i, n in enumerate(names):
        for m in J(f"lowfreq_{n}")["modes"]:
            e = m["parity"] == "even"
            y.plot(i, np.sqrt(m["Omega2"]), "o" if e else "s", color=C[0] if e else C[1], ms=7, mec="white")
    y.plot([], [], "o", color=C[0], label="$x$ の偶関数")
    y.plot([], [], "s", color=C[1], label="$x$ の奇関数")
    y.set(xticks=range(4), xticklabels=lab, ylabel=r"成長率 $\Omega$ $[1/M]$", title=r"(b) 候補D:$\ell=0$ の不安定モード", ylim=(0, 1.15), xlim=(-.5, 3.5))
    y.legend(fontsize=8, loc="upper left")
    save(fig, "fig3_stability")


if __name__ == "__main__":
    fig1(), fig2(), fig3()
