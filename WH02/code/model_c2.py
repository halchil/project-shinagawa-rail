"""モデル C': 2111.09857 の beyond Horndeski 解。縮約作用を定義式から組み、場の方程式・可逆性・喉での接続を調べる。

計量 -N²dt²+A²dl²+c²dΩ、s=φ_l/A、X=-s²/2。理論関数は X=y²(-1+√2 b y) の媒介変数 y で与えられる(同論文付録 A)。
b=0 で種の Horndeski 理論(Lu-Pang)に戻る。
"""
import mpmath as mp
import numpy as np
import sympy as sp
from common import save, table
from scipy.integrate import quad
from scipy.optimize import brentq

mp.mp.dps = 60
l, th, ph, t = sp.symbols("l theta varphi t", real=True)
b, al = sp.symbols("b alpha", positive=True)
N, A, c, Y = (sp.Function(n)(l) for n in "NAcY")


def reduced_lagrangian(seed=False, sign=-1, printed_F5=False):
    """共変作用 L2..L5, L4bH, L5bH に静的球対称の場を代入する。sign は φ' の符号。"""
    from model_c import CO, ricci
    sub = dict(zip(CO, (t, l, th, ph), strict=False))
    n2, a2, c2 = (sp.Function(n)(CO[1]) for n in "NAc")
    Ric, _, gi = ricci(sp.diag(-n2**2, a2**2, c2**2, c2**2 * sp.sin(CO[2]) ** 2))
    Rm = [sp.simplify(Ric[i, i] * gi[i, i]).subs(sub).doit() for i in range(4)]
    R = sp.simplify(sum(Rm))
    Gm = [r - R / 2 for r in Rm]
    y = sp.Symbol("y", positive=True)
    q = 1 - sp.sqrt(2) * b * y
    X = -(y**2) * q
    Xy = X.diff(y)
    den = 3 * sp.sqrt(2) * b * y - 2
    G2 = 8 * al * y**4 * sp.sqrt(q)
    k = sp.sqrt(2) * b
    G3 = -sp.Rational(32, 3) * al / k**2 * (2 + k * y) * sp.sqrt(1 - k * y)  # dG3/dy=16αy/√(1-ky)
    G4 = (1 - 4 * al * y**2) * sp.sqrt(q)
    G4X = G4.diff(y) / Xy
    G5X = -8 * al / (y**2 * den * sp.sqrt(q))
    G5 = 16 * al * sp.atanh(sp.sqrt(q))
    assert sp.simplify(G5.diff(y) - G5X * Xy) == 0
    assert sp.simplify(G3.diff(y) - 16 * al * y / sp.sqrt(q)) == 0
    F4 = b * (1 - 2 * sp.sqrt(2) * b * y) * (4 * al * y**2 + 1) / (2 ** sp.Rational(3, 2) * y**3 * den * q ** sp.Rational(5, 2))
    F5 = -sp.sqrt(2) * al * b * (1 - 2 * sp.sqrt(2) * b * y) / (3 * y**3 * den * q ** sp.Rational(7, 2))
    if printed_F5:  # arXiv 版付録 A の印刷どおり(y^5)。本文の変換則と縮退条件 X G5X F4=3F5(G4-2X G4X) からは y^3
        F5 = F5 / y**2
    degeneracy = sp.simplify(X * G5X * F4 - 3 * F5 * (G4 - 2 * X * G4X))
    assert (degeneracy == 0) != printed_F5
    if seed:  # b=0: 種の Horndeski 理論。X=-y²
        X, G2, G3, G4, G4X, G5, G5X, F4, F5 = (-(y**2), 8 * al * y**4, 8 * al * y**2, 1 - 4 * al * y**2, 4 * al,
                                              -8 * al * sp.log(y), 4 * al / y**2, sp.Integer(0), sp.Integer(0))
    on = lambda e: e.subs(y, Y)
    s = sign * sp.sqrt(-2 * X).subs(y, Y)
    P = [N.diff(l) * s / (N * A), s.diff(l) / A, c.diff(l) * s / (c * A)]  # ∇^μ∇_μ φ の対角成分
    d = [P[0], P[1], P[2], P[2]]
    e1 = sum(d)
    e2 = sum(d[i] * d[j] for i in range(4) for j in range(i))
    e3 = sum(d[i] * d[j] * d[k] for i in range(4) for j in range(i) for k in range(j))
    p2 = 2 * P[0] * P[2] + P[2] ** 2
    p3 = P[0] * P[2] ** 2
    Xo = on(X)
    L = (on(G2) - on(G3) * e1 + on(G4) * R + 2 * on(G4X) * e2 + on(G5) * sum(Gm[i] * d[i] for i in range(4)) - on(G5X) * e3
         + 4 * Xo * on(F4) * p2 + 12 * Xo * on(F5) * p3)
    return N * A * c**2 * L


ARGS = [(n, k) for n in "NAcY" for k in (2, 1, 0)]


def partials(L):
    """作用密度の、場とその微分についての偏微分を数値関数にする。"""
    F = dict(N=N, A=A, c=c, Y=Y)
    sy = {(n, k): sp.Symbol(f"{n}{k}") for n, k in ARGS}
    for n, k in ARGS:
        L = L.subs(F[n].diff(l, k) if k else F[n], sy[n, k])
    order = [sy[a] for a in ARGS] + [b, al]
    return {a: sp.lambdify(order, L.diff(sy[a]), "mpmath", cse=True) for a in ARGS}


def background(alpha, lam, M=1, seed=False):
    """2111.09857 の解(r²=l²+r0²)。seed=True なら種の計量。"""
    M, alpha, lam = mp.mpf(M), mp.mpf(alpha), mp.mpf(lam)
    h = lambda r: 1 + r * r / (2 * alpha) * (1 - mp.sqrt(1 + 8 * alpha * M / r**3))
    r0 = (M + mp.sqrt(M * M - alpha * lam**3 * (2 - lam) ** 3)) / (lam * (2 - lam))
    B = mp.mpf(0) if seed else r0 / lam
    r = lambda x: mp.sqrt(x * x + r0 * r0)
    y = lambda x: (1 - mp.sqrt(h(r(x)))) / (mp.sqrt(2) * r(x))
    q = lambda x: 1 - mp.sqrt(2) * B * y(x)
    return dict(N=lambda x: mp.sqrt(h(r(x))), A=lambda x: x / r(x) / mp.sqrt(h(r(x)) * q(x)), c=r, Y=y, r0=r0, b=B, h=h)


def jets(bg, x):
    return [mp.diff(bg[n], x, k) if k else bg[n](x) for n, k in ARGS]


def momentum(P, n, bg, alpha, x):
    """運動量 π=∂L/∂f'-(∂L/∂f'')'。全微分は解に沿った高精度の数値微分。"""
    g = lambda k: (lambda z: P[n, k](*jets(bg, z), bg["b"], mp.mpf(alpha)))
    return g(1)(x) - mp.diff(g(2), x)


def euler_lagrange(P, n, bg, alpha, x):
    g = lambda k: (lambda z: P[n, k](*jets(bg, z), bg["b"], mp.mpf(alpha)))
    return g(0)(x) - mp.diff(g(1), x) + mp.diff(g(2), x, 2)


def weak_form(P, bg, alpha):
    """喉をまたぐ試験関数 η=(1-l²)^4 での作用の一次変分 dS[N+εη]/dε。喉に源が要らなければ 0 になる。

    分布の計算を使わず、∫(L_N η+L_N' η'+L_N'' η'')dl を直接積分する(左右対称なので 2 倍)。"""
    eta = [lambda x: (1 - x * x) ** 4, lambda x: -8 * x * (1 - x * x) ** 3, lambda x: -8 * (1 - x * x) ** 3 + 48 * x * x * (1 - x * x) ** 2]
    def g(x):
        J = jets(bg, x)
        return sum(P["N", k](*J, bg["b"], mp.mpf(alpha)) * eta[k](x) for k in range(3))
    xs, ws = np.polynomial.legendre.leggauss(40)
    return float(2 * sum(mp.mpf(w) / 2 * g((mp.mpf(z) + 1) / 2) for z, w in zip(xs, ws, strict=False)))


def singular_radius(alpha, lam, M=1.0):
    """1-√h=(2/3)(λ r/r0)(W^{-1}=1/3)となる半径 r_* と喉半径 r0。"""
    h = lambda r: 1 + r * r / (2 * alpha) * (1 - np.sqrt(1 + 8 * alpha * M / r**3)) if alpha else 1 - 2 * M / r
    r0 = (M + np.sqrt(M * M - alpha * lam**3 * (2 - lam) ** 3)) / (lam * (2 - lam))
    Wi = lambda r: 1 - r0 / (lam * r) * (1 - np.sqrt(h(r)))
    return r0, brentq(lambda r: Wi(r) - 1 / 3, r0 * (1 + 1e-9), 50 * r0), h, Wi


def phi_dependent_case(a, m):
    """2206.11013 の φ 依存写像(式中の A=a+√|α|/ψ)。最大の交点 f=A(喉)と f=A/2(非可逆点)を探す。√|α|=1、α<0。"""
    f = lambda r: 1 - r * r / 2 + np.sqrt(np.maximum(r**4 - 8 * m * r + 8, 0)) / 2
    r = np.geomspace(1e-2, 400 * m, 400000)
    big = lambda g: (lambda i: r[i[-1]] if len(i) else np.nan)(np.where(np.diff(np.sign(g)) != 0)[0])
    ok = r**4 - 8 * m * r + 8 > 0
    rp = r[~ok].max() if (~ok).any() else 0
    A_ = a + 1 / r
    r0 = big(np.where(r > rp, f(r) - A_, -1))
    return r0, big(np.where((r > rp) & (f(r) > 0), f(r) - A_ / 2, -1))


def main():
    alpha, lam = "0.3", "0.4"
    allq = {sd: partials(reduced_lagrangian(sd)) for sd in (True, False)}
    printed = partials(reduced_lagrangian(printed_F5=True))
    res, rows = {}, []
    for name, seed in (("seed", True), ("image", False)):
        bg = background(alpha, lam, seed=seed)
        for x in (0.7, 2.0, 5.0):
            ev = [euler_lagrange(allq[seed], n, bg, alpha, mp.mpf(x)) for n in "NAcY"]
            # 規模の比較のため、種理論の係数を 1% 変えた場合の残差も記録する
            bad = euler_lagrange(allq[seed], "N", bg, str(float(alpha) * 1.01), mp.mpf(x))
            rows.append([name, x] + [float(abs(v)) for v in ev] + [float(abs(bad))])
        res[name] = max(max(r[2:6]) for r in rows if r[0] == name)
    table("C2_residual", ["theory", "l/M", "E_N", "E_A", "E_c", "E_Y", "E_N(alphaを1%変更)"], rows)
    bg = background(alpha, lam)
    res_printed = max(float(abs(euler_lagrange(printed, n, bg, alpha, mp.mpf(2)))) for n in "NAcY")
    mom = []
    for x in ("1e-2", "1e-3", "1e-4"):
        pN, pc = (momentum(allq[False], n, bg, alpha, mp.mpf(x)) for n in "Nc")
        g4 = (1 - 4 * mp.mpf(alpha) * bg["Y"](mp.mpf(x)) ** 2) * mp.sqrt(1 - mp.sqrt(2) * bg["b"] * bg["Y"](mp.mpf(x)))
        mom.append([float(mp.mpf(x)), float(pN), float(pc), float(g4), float(g4 / mp.mpf(x))])
    weak = weak_form(allq[False], bg, alpha)
    table("C2_throat_momentum", ["l/M", "pi_N", "pi_c", "G4", "G4/l"], mom)
    sr = []
    for a_ in (0.0, .1, .5, .9):
        for lm in (.05, .2, .4, .6, .8, .95):
            if a_ <= 1 / (lm**3 * (2 - lm) ** 3):
                r0, rs, h, Wi = singular_radius(a_, lm)
                sr.append([a_, lm, r0, rs, rs / r0])
    table("C2_singular_radius", ["alpha/M2", "lambda", "r0/M", "r_*/M", "r_*/r0"], sr)
    pd = []
    for a_ in (.1, .5, .8):
        for m in (2.0, 5.0, 20.0):
            r0, rs = phi_dependent_case(a_, m)
            pd.append([a_, m, r0, rs, bool(rs < r0)])
    table("C2_phi_dependent", ["a", "M/sqrt|alpha|", "r0", "r_*", "r_*<r0"], pd)
    # NEC(実効)と通過時間
    r0, rs, h, Wi = singular_radius(.3, .4)
    f = lambda r: h(r) * Wi(r)
    e = 1e-5
    fp = (-3 * f(r0) + 4 * f(r0 + e) - f(r0 + 2 * e)) / (2 * e)
    r1 = 20.0
    g = lambda u: 2 * u / np.sqrt(h(r0 + u * u) * f(r0 + u * u))
    tm = 2 * quad(g, 1e-7, np.sqrt(r1 - r0), limit=300)[0]
    ts = 2 * quad(lambda r: 1 / h(r), r0, r1)[0]
    val = dict(res_seed=res["seed"], res_image=res["image"], res_printed=res_printed, res_bad=min(r[6] for r in rows), r0=r0, rs=rs, rs_ratio=rs / r0,
               rs_ratio_min=min(r[4] for r in sr), rs_ratio_max=max(r[4] for r in sr), pi_N=mom[-1][1], pi_c=mom[-1][2],
               weak=weak, sigma_hat=-mom[-1][1] / float(bg["r0"]) ** 2, pi_N_GR=float(4 * r0 * np.sqrt(h(r0))), G4_slope=mom[-1][4], G4_last=mom[-1][3], nec_throat=-fp / r0,
               phi_dep_ok=all(r[4] for r in pd), t_matter=tm, t_seed=ts, t_flat=2 * (r1 - r0), r1=r1)
    save("C2", val)
    print(val)
    for r in rows + mom:
        print(r)


if __name__ == "__main__":
    main()
