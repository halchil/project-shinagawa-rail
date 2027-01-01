"""図の生成。results/ と計算関数から描く。使い方: python code/figures.py"""
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import model_c2 as C2
import numpy as np
from common import D_LY, FIG, load
from matplotlib import font_manager
from matplotlib.colors import LinearSegmentedColormap, TwoSlopeNorm

INK, INK2, GRID = "#191919", "#666666", "#e4e4e4"
BLUE, ORANGE, AQUA = "#257de0", "#f47230", "#00b894"
for p in ("C:/texlive/2023/texmf-dist/fonts/opentype/public/haranoaji/HaranoAjiGothic-Regular.otf", "C:/Windows/Fonts/YuGothM.ttc"):
    try:
        font_manager.fontManager.addfont(p)
        plt.rcParams["font.family"] = font_manager.FontProperties(fname=p).get_name()
        break
    except (OSError, RuntimeError):
        continue
plt.rcParams.update({"font.size": 9, "axes.edgecolor": INK2, "axes.labelcolor": INK, "xtick.color": INK2, "ytick.color": INK2,
                     "axes.spines.top": False, "axes.spines.right": False, "axes.grid": True, "grid.color": GRID, "grid.linewidth": .6,
                     "axes.axisbelow": True, "mathtext.fontset": "cm", "axes.unicode_minus": False, "legend.frameon": False, "lines.linewidth": 2})


def out(fig, name):
    FIG.mkdir(exist_ok=True)
    fig.savefig(FIG / f"{name}.pdf", bbox_inches="tight")
    fig.savefig(FIG / f"{name}.png", dpi=150, bbox_inches="tight")
    plt.close(fig)


def fig1():
    fig, ax = plt.subplots(1, 2, figsize=(7.4, 3.1))
    a = ax[0]
    y1, y2 = np.linspace(-.5, 0, 200), np.linspace(0, 1 / 6 - 1e-4, 800)
    a.plot(y1, np.sqrt((1 - 6 * y1) / (1 - 2 * y1)), color=ORANGE)
    a.plot(y2, np.sqrt((1 - 2 * y2) / (1 - 6 * y2)), color=BLUE)
    a.axvspan(1 / 6, .5, color="#dddddd", lw=0)
    a.axvspan(.5, .62, color="#bbbbbb", lw=0)
    a.text(1 / 3, 2.0, "無効\n勾配不安定\n$K<0<G$", ha="center", va="center", color=INK)
    a.text(.56, 2.0, "無効\nゴースト", ha="center", va="center", color=INK, rotation=90)
    a.text(-.27, 1.62, "空間的勾配(A′)", ha="center", color=INK)
    a.text(-.02, 2.35, "時間的\n勾配(A)", ha="center", color=INK)
    a.axhline(1, color=INK2, lw=1)
    a.set(xlim=(-.5, .62), ylim=(.8, 3), xlabel=r"$y=\alpha X/\Lambda^4$", ylabel="擾乱の速度 / c", title="(a) 有効な領域と擾乱の速度")
    b = ax[1]
    v = np.linspace(.002, 1 / 6 - 1e-6, 4000)
    b.plot(np.sqrt((1 - 2 * v) / (1 - 6 * v)), ((1 - 6 * v) * (1 - 2 * v)) ** .375 / (2 * v) ** .25, color=BLUE)
    c = load("A")
    b.plot(c["cs_005"], c["lam3_005"], "o", color=BLUE, ms=8, mec="white")
    b.annotate("$y=0.05$", (c["cs_005"], c["lam3_005"]), (1.5, 1.8), color=INK)
    b.set(xscale="log", yscale="log", xlim=(1, 200), xlabel="$c_s/c$", ylabel=r"$\Lambda_3/\Lambda$", title="(b) 速いほど適用限界が下がる")
    fig.tight_layout()
    out(fig, "fig1_modelA")


def fig2():
    fig, a = plt.subplots(figsize=(4.6, 3.6))
    x = np.linspace(0, 10, 50)
    for n, c, t in ((1, INK2, "光(計量 g)"), (load("A")["cs_005"], BLUE, "$y=0.05$"), (load("A")["cs_010"], ORANGE, "$y=0.10$")):
        a.plot(x, x / n, color=c)
        a.text(10.15, 10 / n, f"{t}  {10 / n:.2f} 年", va="center", color=INK)
    a.fill_between(x, x, 10.8, color="#f1f1f1", lw=0)
    a.text(.4, 9.6, "光円錐の内側:地球からの\n操作で変えられる範囲", color=INK, va="center")
    a.set(xlim=(0, 10), ylim=(0, 10.8), xlabel="地球からの距離(光年)", ylabel="時刻(年)")
    out(fig, "fig2_cones")


def fig3():
    fig, ax = plt.subplots(1, 2, figsize=(7.4, 3.0))
    a = ax[0]
    R = D_LY / np.pi
    t = np.linspace(0, np.pi, 200)
    a.plot(R * np.cos(t), R * np.sin(t), color=BLUE)
    a.plot([R, -R], [0, 0], color=ORANGE)
    a.plot([R, -R], [0, 0], "o", color=INK, ms=7)
    a.text(R, -.55, "地球 A", ha="center", color=INK)
    a.text(-R, -.55, "目的地 B", ha="center", color=INK)
    a.text(0, R + .2, "ブレーン上の光:10 年", ha="center", color=INK)
    a.text(0, .2, f"外部空間の弦:{load('B')['t_pi']:.2f} 年", ha="center", color=INK)
    a.set(aspect="equal", xlim=(-4.6, 4.6), ylim=(-1, 4), xlabel="X(光年)", ylabel="Y(光年)", title=r"(a) $\theta=\pi$ の弧と弦")
    b = ax[1]
    th = np.linspace(1e-3, np.pi, 200)
    b.plot(th, D_LY * (1 - np.sinc(th / 2 / np.pi)), color=BLUE)
    b.plot(th, D_LY * th**2 / 24, color=INK2, lw=1.2, ls="--")
    b.text(1.55, 1.35, r"厳密値 $D(1-\frac{\sin(\theta/2)}{\theta/2})$", color=INK, ha="right", va="bottom")
    b.text(2.9, 3.75, r"$D\theta^2/24$", color=INK, ha="right")
    b.set(xlabel=r"中心角 $\theta$(rad)", ylabel="短縮(年)", title="(b) 既に曲がっている場合の短縮", xlim=(0, np.pi), ylim=(0, 4.2))
    fig.tight_layout()
    out(fig, "fig3_modelB")


def fig4():
    fig, ax = plt.subplots(1, 2, figsize=(7.4, 2.9))
    x = np.linspace(-4, 4, 400)
    a = ax[0]
    a.plot(x, np.sqrt(1 + x * x), color=BLUE)
    a.plot(x, abs(x), color=INK2, lw=1.2, ls="--")
    a.annotate("喉:面積の最小値", (0, 1), (0, 3.2), arrowprops=dict(arrowstyle="-", color=INK2), ha="center", color=INK)
    a.text(2.55, 1.9, r"$|\ell|/a$(平坦)", color=INK)
    a.set(xlabel=r"$\ell/a$", ylabel="面積半径 $r/a$", title="(a) 面積半径", ylim=(0, 4.2))
    b = ax[1]
    b.plot(x, -2 / (1 + x * x) ** 2, color=ORANGE)
    b.axhline(0, color=INK2, lw=1)
    b.set(xlabel=r"$\ell/a$", ylabel=r"$\kappa a^2(\varepsilon+p_r)$", title="(b) ヌルエネルギー条件の破れ", ylim=(-2.2, .3))
    fig.tight_layout()
    out(fig, "fig4_modelC")


def fig5():
    r0, rs, h, Wi = C2.singular_radius(.3, .4)
    fig, ax = plt.subplots(1, 2, figsize=(7.4, 3.0))
    a = ax[0]
    r = np.linspace(r0, 10, 400)
    a.plot(r / r0, Wi(r), color=BLUE)
    a.plot([1, rs / r0], [0, 1 / 3], "o", color=INK, ms=7, mec="white", clip_on=False, zorder=5)
    a.text(1.06, .02, "喉 $r_0$", color=INK)
    a.text(rs / r0 + .07, .3, f"写像の非可逆点 $r_*={rs / r0:.2f}\\,r_0$", color=INK)
    a.set(xlabel="$r/r_0$", ylabel="$W^{-1}$", ylim=(0, 1), title="(a) 写像の係数")
    b = ax[1]
    x = np.linspace(-3, 3, 401)
    rr = np.sqrt(x * x + r0 * r0)
    y = (1 - np.sqrt(h(rr))) / (np.sqrt(2) * rr)
    g = (1 - 1.2 * y * y) * np.sqrt(np.maximum(Wi(rr), 0))
    b.plot(x, g, color=BLUE)
    b.plot(x[x <= 0], -g[x <= 0], color=ORANGE, ls="--")
    b.axhline(0, color=INK2, lw=1)
    b.text(-2.9, .82, "正の枝:喉に源が必要", color=INK)
    b.text(-2.9, -.92, "解析接続:$G_4<0$", color=INK)
    b.set(xlabel=r"$\ell/M$", ylabel="$G_4$", ylim=(-1.1, 1.1), title="(b) 曲率項の係数は喉で零")
    fig.tight_layout()
    out(fig, "fig5_beyond")


def fig6():
    fig, a = plt.subplots(figsize=(6.0, 4.0))
    tp, n = np.linspace(0, 1.5, 400), np.linspace(1, 2.5, 400)
    Z = 1 - 1 / n[:, None] - tp[None, :]
    cm = LinearSegmentedColormap.from_list("d", [ORANGE, "#efefef", BLUE])
    m = a.pcolormesh(tp, n, Z, cmap=cm, norm=TwoSlopeNorm(0, -1, .6), rasterized=True, shading="auto")
    a.contour(tp, n, Z, [0], colors=INK, linewidths=2)
    a.axvspan(1, 1.5, facecolor="none", edgecolor=INK2, hatch="///", lw=0)
    a.text(1.25, 1.75, "地球から敷設\n$t_p=D/u\\geq D/c$", ha="center", va="center", color=INK, bbox=dict(fc="white", ec="none", pad=3))
    for k, t in ((load("cmp")["nA"], "A  $y=0.05$"), (load("cmp")["nB"], r"B  $\theta=\pi$")):
        a.plot(0, k, "o", color=INK, ms=8, mec="white", clip_on=False, zorder=5)
        a.annotate(t, (0, k), (.32, 1.06) if k < 1.3 else (.04, k + .04), color=INK,
                   arrowprops=dict(arrowstyle="-", color=INK2) if k < 1.3 else None)
    a.text(.2, 2.2, r"$\Delta>0$", color=INK, fontsize=12)
    a.text(.7, 1.25, r"$\Delta<0$", color=INK, fontsize=12)
    a.grid(False)
    a.set(xlabel="準備と変換の時間 $(t_p+\\tau)/(D/c)$", ylabel="外部光に対する速度比 $n$", xlim=(0, 1.5), ylim=(1, 2.5))
    cb = fig.colorbar(m, ax=a)
    cb.set_label(r"到着差 $\Delta/(D/c)$")
    cb.outline.set_visible(False)
    out(fig, "fig6_phase")


if __name__ == "__main__":
    for f in (fig1, fig2, fig3, fig4, fig5, fig6):
        f()
    import sys
    if "--sheet" in sys.argv:
        from PIL import Image
        ims = [Image.open(p).convert("RGB") for p in sorted(FIG.glob("*.png"))]
        w = max(i.width for i in ims)
        S = Image.new("RGB", (2 * w, sum(max(ims[k].height, ims[k + 1].height) for k in (0, 2, 4))), "white")
        yy = 0
        for k in (0, 2, 4):
            S.paste(ims[k], (0, yy))
            S.paste(ims[k + 1], (w, yy))
            yy += max(ims[k].height, ims[k + 1].height)
        S.save(sys.argv[-1])
