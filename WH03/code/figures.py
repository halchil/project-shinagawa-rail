"""図。results/*.json と背景の解析式から作る。"""
import json
import pathlib

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

import regular as G

ROOT = pathlib.Path(__file__).resolve().parents[1]
J = lambda n: json.loads((ROOT/f"results/{n}.json").read_text(encoding="utf8"))
C = ["#257de0", "#f47230", "#00b894"]
INK, MUT, GRID = "#191919", "#666666", "#e7e7e7"
plt.rcParams.update({"font.family": ["Yu Gothic", "Meiryo", "DejaVu Sans"], "mathtext.fontset": "dejavusans",
                     "pdf.fonttype": 42, "font.size": 9, "axes.edgecolor": MUT, "axes.labelcolor": INK, "text.color": INK,
                     "xtick.color": MUT, "ytick.color": MUT, "axes.grid": True, "grid.color": GRID, "grid.linewidth": .7,
                     "axes.spines.top": False, "axes.spines.right": False, "axes.axisbelow": True, "lines.linewidth": 1.8,
                     "legend.frameon": False, "axes.unicode_minus": False, "axes.titlesize": 9.5, "axes.titlelocation": "left"})
a, lam = .3, .4


def save(fig, n):
    for e in ("pdf", "png"):
        fig.savefig(ROOT/f"figures/{n}.{e}", dpi=170, bbox_inches="tight")
    plt.close(fig)


def two():
    return plt.subplots(1, 2, figsize=(7.4, 3.0), gridspec_kw=dict(wspace=.32))


def fig1():
    l = np.linspace(-4, 4, 1200)
    f = G.fields_np(a, lam, l)
    fig, (x, y) = two()
    x.plot(l, f["R"][0], color=C[0])
    x.plot([0], [f["r0"]], "o", color=C[0], ms=8, mec="white", mew=2)
    x.set(xlabel=r"$\ell/M$", ylabel=r"$R/M$", title="(a) 喉と、左右で共通の法線の向き", ylim=(2.6, 5.4))
    x.text(0, 2.78, r"喉 $r_0$", ha="center", color=INK)
    for s in (-2.2, 1.0):
        x.annotate("", (s+1.2, 4.75), (s, 4.75), arrowprops=dict(arrowstyle="->", color=MUT))
        x.text(s+.6, 4.87, r"$+\partial_\ell$", ha="center", color=MUT)
    p = f["p"][0]
    y.plot(l, p, color=C[0], label=r"偶 $\varphi(-\ell)=\varphi(\ell)$")
    m = l < 0
    y.plot(l[m], -p[m], color=C[1], label=r"奇 $\varphi(-\ell)=-\varphi(\ell)$")
    v = J("printed")["phi1_printed"]
    y.axhline(v, color=MUT, lw=1.5, ls=(0, (6, 4)))
    y.text(-3.9, v + .008, r"印刷された $\phi_1$(実際は $d\phi/dr|_{r_0}$)", color=MUT, fontsize=8)
    y.set(xlabel=r"$\ell/M$", ylabel=r"$M\,d\varphi/d\ell$", title=r"(b) $\varphi'$ は喉で零になる", ylim=(-.25, .22))
    y.legend(loc="upper right", fontsize=8)
    save(fig, "fig1_throat")


def fig2():
    r0 = G.fields_np(a, lam, np.array([1.]))["r0"]
    k = np.sqrt(2)*r0/lam
    l = np.linspace(1e-3, 12, 3000)
    f = G.fields_np(a, lam, l)
    X = -f["y"]**2*(1-k*f["y"])*1e3
    G4 = (1-4*a*f["y"]**2)*f["w"]
    i = np.argmin(X)
    fig, (x, y) = two()
    for sl, c, n in ((slice(0, i+1), C[1], r"喉から $r_*$ まで"), (slice(i, None), C[0], r"$r_*$ から無限遠")):
        x.plot(f["R"][0][sl], X[sl], color=c, label=n)
        y.plot(X[sl], G4[sl], color=c, label=n)
    for q, px, py in ((x, f["R"][0][i], X[i]), (y, X[i], G4[i])):
        q.plot([px], [py], "o", color=INK, ms=7, mec="white", mew=1.5)
    x.text(f["R"][0][i]+.25, X[i]-.02, r"$r_*$", color=INK)
    y.text(X[i]+.03, G4[i]-.03, r"$r_*$", color=INK)
    x.set(xlabel=r"$r/M$", ylabel=r"$10^3\,M^2X$", title=r"(a) $X$ は $r_*$ で折り返す")
    y.set(xlabel=r"$10^3\,M^2X$", ylabel=r"$G_4$", title=r"(b) 一つの $X$ に二つの $G_4$")
    x.legend(fontsize=8, loc="lower right")
    y.legend(fontsize=8, loc="center right")
    save(fig, "fig2_branches")


def fig3():
    P = J("offshell")
    fig, (x, y) = two()
    for (kd, n), c, mk in zip((("I", "正則化 I"), ("II", "正則化 II"), ("III", "III(種の作用への代入)")), C, "os^"):
        rr = [r for r in J(f"regular_{kd}") if r["var"] == "N" and r["test"] == "poly-even" and r["L"] == 1.0]
        x.loglog([r["eps"] for r in rr], [abs(r["value"] + 2*P["P_N_image"]) for r in rr], mk+"-", color=c, ms=6, label=n)
    x.set(xlabel=r"正則化の幅 $\varepsilon$", ylabel=r"$|\delta S_N+2P_N(0^+)|/M$", title=r"(a) I, II は $-15.08$、III は別の値へ".replace("15.08", f"{2*P['P_N_image']:.2f}"))
    x.legend(fontsize=8, loc="lower right", bbox_to_anchor=(1, .12))
    cc = [r for r in J("pathA_conv") if r["tag"].startswith("cut")]
    e = [float(r["tag"].split("<")[1]) for r in cc]
    y.loglog(e, [abs(r["diff"]) for r in cc], "o-", color=C[0], ms=6)
    y.set(xlabel=r"除いた幅 $|\ell|<\epsilon$", ylabel="中心部を除いたことによる差", title=r"(b) 4次元の直接変分:中心部の寄与は零へ")
    save(fig, "fig3_weak")


def fig4():
    c = J("counter")
    r0 = G.fields_np(a, lam, np.array([1.]))["r0"]
    b1 = r0/lam
    r = np.linspace(.7*r0, 1.6*r0, 200)
    la = r/b1
    M = ((1 + 2*a*(1-(1-la)**2)/r**2)**2 - 1)*r**3/(8*a)
    PN = 4*r*(1-la)*(1+2*a*la/r**2)
    PR = 2*((2-2*la+la**2) - a*la**3*(4-3*la)/r**2)
    fig, ax = two()
    for q, base, add, n in ((ax[0], PN, c["c0"]*r**2 + 2*c["c1"], r"$P_N(0^+)/M$"), (ax[1], PR, 2*c["c0"]*(1-la)*r, r"$P_R(0^+)$")):
        q.plot(M, base, color=C[0], label=r"変換後の作用($F_5$ は $y^3$)")
        q.plot(M, base+add, color=C[1], label=r"$c_0,c_1$ の項を加えた作用")
        q.axhline(0, color=MUT, lw=.8)
        q.plot([1], [0], "o", color=C[1], ms=8, mec="white", mew=2)
        q.set(xlabel=r"質量 $M$(加えた作用で源が消える質量を1とする)", ylabel=n)
    ax[0].set_title("(a) エネルギー成分")
    ax[1].set_title("(b) 接線圧力の成分")
    ax[0].legend(fontsize=8, loc="lower left")
    save(fig, "fig4_surface_term")


if __name__ == "__main__":
    for g in (fig1, fig2, fig3, fig4):
        g()
    print("figures: 4")
