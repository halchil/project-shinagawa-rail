"""モデル C: 反転符号スカラー場が支える Ellis 型時空。計量と作用から場の方程式・不変量・接合・動径摂動を計算する。"""
import numpy as np
import sympy as sp
from common import D_LY, KAPPA, LY, MSUN, C, G, save, table
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

t, l, th, ph = sp.symbols("t ell theta varphi", real=True)
a, kap = sp.symbols("a kappa", positive=True)
CO = [t, l, th, ph]


def ricci(g):
    gi = g.inv()
    n = 4
    Gam = [[[sum(gi[i, m] * (g[m, j].diff(CO[k]) + g[m, k].diff(CO[j]) - g[j, k].diff(CO[m])) for m in range(n)) / 2
             for k in range(n)] for j in range(n)] for i in range(n)]
    Riem = lambda i, j, k, m: (Gam[i][j][m].diff(CO[k]) - Gam[i][j][k].diff(CO[m])
                               + sum(Gam[i][k][e] * Gam[e][j][m] - Gam[i][m][e] * Gam[e][j][k] for e in range(n)))
    Ric = sp.Matrix(n, n, lambda j, m: sum(Riem(i, j, i, m) for i in range(n)))
    return Ric, Riem, gi


def background():
    """S=∫√-g[R/(2κ)+(∇φ)²/2]。φ は R_ll の式を積分して決め、残りの全成分に戻して残差を見る。"""
    r2 = l**2 + a**2
    g = sp.diag(-1, 1, r2, r2 * sp.sin(th) ** 2)
    Ric, Riem, gi = ricci(g)
    Ric = Ric.applyfunc(sp.simplify)
    # 変分: R_ab = -κ ∂aφ∂bφ。ll 成分から φ'
    dphi = sp.sqrt(sp.simplify(-Ric[1, 1] / kap))
    phi = sp.integrate(sp.sqrt(2 / kap) * a / r2, l)
    assert sp.simplify(phi.diff(l) ** 2 - dphi**2) == 0
    Rs = sp.simplify(sum(gi[i, i] * Ric[i, i] for i in range(4)))
    dp = [phi.diff(x) for x in CO]
    kin = sum(gi[i, i] * dp[i] ** 2 for i in range(4))
    T = sp.Matrix(4, 4, lambda i, j: -dp[i] * dp[j] + g[i, j] * kin / 2)  # T_ab=-2/√-g δS/δg^ab
    res = (Ric - g * Rs / 2 - kap * T).applyfunc(sp.simplify)
    sq = r2 * sp.sin(th)
    box = sp.simplify(sum(sp.diff(sq * gi[i, i] * dp[i], CO[i]) for i in range(4)) / sq)
    Kre = sp.simplify(sum(gi[i, i] ** -1 * gi[j, j] * gi[k, k] * gi[m, m] * Riem(i, j, k, m) ** 2
                          for i in range(4) for j in range(4) for k in range(4) for m in range(4)))
    rho, pr, pt = sp.simplify(T[0, 0]), sp.simplify(T[1, 1]), sp.simplify(T[2, 2] / r2)
    anec = sp.integrate(sp.simplify(rho + pr), (l, -sp.oo, sp.oo))
    area2 = (4 * sp.pi * r2).diff(l, 2).subs(l, 0)
    return dict(phi=phi, residual=res, box=box, ricci=Rs, kretschmann=Kre, rho=rho, pr=pr, pt=pt, anec=sp.simplify(anec),
                area2=area2, total=sp.simplify(sp.integrate(rho * 4 * sp.pi * r2, (l, -sp.oo, sp.oo))))


def perturbation():
    """計量全体の動径摂動を δφ=0 ゲージで線形化し、面積摂動 b=δβ の単一方程式を導いて残りの式と照合する。

    δφ=0 は φ'≠0 なので喉でも正則。返り値は b_tt - b_ll + (2a²/(l(l²+a²))) b_l が 0 に簡約されるか。"""
    e = sp.Symbol("e")
    A, Gm, B = (sp.Function(n)(t, l) for n in ("A", "Gm", "B"))
    r2 = l**2 + a**2
    g = sp.diag(-sp.exp(2 * e * A), sp.exp(2 * e * Gm), r2 * sp.exp(2 * e * B), r2 * sp.exp(2 * e * B) * sp.sin(th) ** 2)
    Ric, _, _ = ricci(g)
    lin = lambda x: sp.simplify(sp.diff(x, e).subs(e, 0).doit())
    Rtl, Rtt, Rll, Rth = (lin(Ric[i, j]) for i, j in ((0, 1), (0, 0), (1, 1), (2, 2)))
    # スカラー方程式 (e^{A-G+2B} r² φ')'=0 と残余時間変換から G=A+2B
    # tl 式を時間積分: B' + (l/r²)(B-G)=0 → A
    As = sp.simplify(B.diff(l) * r2 / l - B)
    Gs = sp.simplify(As + 2 * B)
    chk_tl = sp.simplify(Rtl.subs({A: As, Gm: Gs}).doit())
    # R_θθ=0
    eq = sp.simplify(Rth.subs({A: As, Gm: Gs}).doit() / r2)
    master = B.diff(t, 2) - B.diff(l, 2) + 2 * a**2 / (l * r2) * B.diff(l)
    r1 = sp.simplify(eq - master)
    # 残り R_tt=0, R_ll=(背景値は摂動しない: φ' 固定) を master を使って簡約
    Btt = B.diff(l, 2) - 2 * a**2 / (l * r2) * B.diff(l)
    def red(x):
        x = sp.expand(x.subs({A: As, Gm: Gs}).doit())
        for d in (B.diff(t, 2, l, 2), B.diff(t, 2, l), B.diff(t, 2)):
            k = sum(c for v, c in d.variable_count if v == l)
            x = x.subs(d, sp.diff(Btt, l, k) if k else Btt)
        return sp.simplify(sp.expand(x).doit())
    return chk_tl, r1, red(Rtt), red(Rll)


def growth_rate(x0=1e-3, xmax=20.0):
    """λ²b=b''-2b'/(x(1+x²))、喉で偶(x³ の項なし)、無限遠で減衰する解の λ(a=c=1)。"""
    def end(lam, full=False):
        # b=1-λ²x²/2+c4 x⁴: 係数比較で c4=(-λ⁴/2+2λ²)/4... を数値的に解く
        L2 = lam * lam
        c4 = (-L2 * L2 / 2 + 2 * L2) / 4  # 12c4-8c4+2*(2c2)... c2=-λ²/2, 次数2の項
        y0 = [1 - L2 * x0**2 / 2 + c4 * x0**4, -L2 * x0 + 4 * c4 * x0**3]
        s = solve_ivp(lambda x, y: [y[1], L2 * y[0] + 2 * y[1] / (x * (1 + x * x))], (x0, xmax), y0,
                      rtol=1e-11, atol=1e-13, dense_output=full)
        return s if full else (s.y[0, -1] * lam + s.y[1, -1]) * np.exp(-lam * xmax)
    lam = brentq(end, 1.0, 1.7, xtol=1e-12)
    return lam, end


def darboux():
    """b の方程式を χ=(√(1+x²)/x) b' で正則な χ_tt=χ''-Wχ に移す。W を返す(a=1)。"""
    x, L2 = sp.symbols("x Lambda2")
    b = sp.Function("b")(x)
    P = 2 / (x * (1 + x**2))
    bpp = L2 * b + P * b.diff(x)  # λ² b = b'' - P b'
    f = sp.sqrt(1 + x**2) / x
    def red(e):
        b3 = sp.diff(bpp, x).subs(b.diff(x, 2), bpp)
        return e.subs(b.diff(x, 3), b3).subs(b.diff(x, 2), bpp)
    chi = f * b.diff(x)
    c2 = red(sp.expand(sp.diff(chi, x, 2).doit()))
    return sp.factor(sp.simplify(sp.simplify(c2 - L2 * chi) / chi))


def time_domain():
    """正則化した方程式を全直線で時間発展させ、成長率を固有値計算とは別に測る。

    b の式を半直線で直接離散化すると喉で |ℓ|³ 型の非正則な解が混ざり、成長率が正しく出ない(1.98 を得た)。"""
    n, X = 4000, 30.0
    x = np.linspace(-X, X, n + 1)
    dx = x[1] - x[0]
    dt = .5 * dx
    c1 = np.exp(-(x - .5) ** 2)
    c0, W, T, rec = c1.copy(), -3 / (1 + x * x) ** 2, 0, []
    while T < 18:
        r = np.zeros(n + 1)
        r[1:-1] = (c1[2:] - 2 * c1[1:-1] + c1[:-2]) / dx**2 - W[1:-1] * c1[1:-1]
        c0, c1 = c1, 2 * c1 - c0 + dt * dt * r
        T += dt
        rec.append((T, abs(c1[n // 2])))
    rec = np.array(rec)
    m = rec[:, 0] > 12
    return float(np.polyfit(rec[m, 0], np.log(rec[m, 1]), 1)[0])


def matrix_spectrum():
    """-χ''+Wχ の有限差分行列の負の固有値をすべて返す。"""
    from scipy.linalg import eigh_tridiagonal
    n, X = 6000, 30.0
    x = np.linspace(-X, X, n)
    d = x[1] - x[0]
    return eigh_tridiagonal(2 / d**2 - 3 / (1 + x * x) ** 2, -np.ones(n - 1) / d**2, select="v", select_range=(-10, -1e-3))[0]


def junction():
    """両口を同じ Minkowski 空間へ貼る。内側 ℓ=±L(半径 b=√(L²+a²))、外側は半径 b の球を除いた平坦空間。"""
    L = sp.Symbol("L", positive=True)
    r = sp.sqrt(l**2 + a**2)
    b = r.subs(l, L)
    Kin = sp.diag(0, r.diff(l).subs(l, L) / b, r.diff(l).subs(l, L) / b)
    Kex = sp.diag(0, 1 / b, 1 / b)
    j = Kex - Kin
    S = -(j - sp.eye(3) * j.trace()) / kap
    sig, pp = sp.simplify(-S[0, 0]), sp.simplify(S[1, 1])
    Mshell = sp.simplify(4 * sp.pi * b**2 * sig)
    Mbulk = sp.integrate(-a**2 / (kap * (l**2 + a**2) ** 2) * 4 * sp.pi * (l**2 + a**2), (l, -L, L))
    return sig, pp, Mshell, sp.simplify(Mbulk), L, b


def main():
    bg = background()
    assert bg["residual"] == sp.zeros(4) and bg["box"] == 0
    chk = perturbation()
    assert all(x == 0 for x in chk), chk
    lam, _ = growth_rate()
    lamT = time_domain()
    neg = matrix_spectrum()
    W = darboux()
    am = 100.0
    num = lambda e, **k: float(e.subs({kap: KAPPA, a: am, l: k.get("l", 0)}))
    sig, pp, Msh, Mbk, L, b = junction()
    sub = {kap: KAPPA, a: am}
    jr = []
    for Lm in (100, 1000, 1e4, 1e5):
        s = {**sub, L: Lm}
        jr.append([Lm, float(b.subs(s)), float(sig.subs(s)), float(pp.subs(s)), float(Msh.subs(s)) / C**2, float(Mbk.subs(s)) / C**2, 2 * Lm / C])
    table("C_junction", ["L_m", "radius_m", "sigma_J_m2", "p_J_m2", "shell_mass_kg(片口)", "bulk_mass_kg", "2L/c_s"], jr)
    table("C_profile", ["ell_m", "r_m", "rho_J_m3", "p_r_J_m3", "p_t_J_m3", "K_m-4"],
          [[x, (x * x + am * am) ** .5, num(bg["rho"], l=x), num(bg["pr"], l=x), num(bg["pt"], l=x), num(bg["kretschmann"], l=x)]
           for x in (0, 50, 100, 200, 500, 1000)])
    # 人の通過: 横方向の潮汐 γ²β²c² ξ a²/r⁴ ≤ g、崩壊までの時間 (a/λc) ln(1/ε)、ε=Gm/(a c²)
    xi, g0, m = 2.0, 9.80665, 70.0
    vmax = lambda am_: (lambda q: C * q / np.sqrt(1 + q * q))(am_ / C * np.sqrt(g0 / xi))
    coll = lambda am_: am_ / (lam * C) * np.log(am_ * C**2 / (G * m))
    cross = lambda am_: 2 * am_ / vmax(am_)
    amin = brentq(lambda z: cross(10**z) - coll(10**z), 2, 9)
    table("C_human", ["a_m", "v_max_m_s", "t_cross_2a_s", "t_collapse_s"],
          [[A, vmax(A), cross(A), coll(A)] for A in (1e2, 1e4, 1e6, 10**amin, 1e7, 1e8)])
    Lx = LY
    val = dict(phi=str(bg["phi"]), ricci=str(bg["ricci"]), kretschmann=str(bg["kretschmann"]), rho=str(bg["rho"]), pr=str(bg["pr"]),
               pt=str(bg["pt"]), anec=str(bg["anec"]), total=str(bg["total"]), area2=str(bg["area2"]),
               rho0=num(bg["rho"]), nec0=num(bg["rho"] + bg["pr"]), anec_si=float(bg["anec"].subs(sub)),
               total_kg=float(bg["total"].subs(sub)) / C**2, total_msun=float(bg["total"].subs(sub)) / C**2 / MSUN,
               kret0=num(bg["kretschmann"]), lam=lam, lam_time=lamT, W=str(W), n_unstable=len(neg), lam_matrix=float(np.sqrt(-neg[0])), T_unstable=1 / lam, tau_100m_us=am / (lam * C) * 1e6,
               sigma=str(sig), p_shell=str(pp), Mshell=str(Msh), Mbulk=str(Mbk), eps_human=G * m / (am * C**2),
               coll_100m_us=coll(am) * 1e6, cross_100m_s=cross(am), vmax_100m=vmax(am), a_min_human_m=10**amin,
               mass_min_human_msun=np.pi * 10**amin * C**2 / (2 * G) / MSUN, v_min_human=vmax(10**amin),
               delta_L1ly=D_LY - 2 * Lx / LY)
    save("C", val)
    print(val)


if __name__ == "__main__":
    main()
