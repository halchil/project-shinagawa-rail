"""多倍長の残差(E1, E2, 右側原解、F5 の印刷式と修正式)、喉の展開、縮退する場合の走査。
縮約作用の偏微分を記号で作り、背景の l 微分は mp.taylor で取る。閉形式 (BG.E2N) は使わず、最後に比べるだけ。"""
import csv
import functools
import json
import sys

import mpmath as mp
import sympy as sp

import model as m
from derive_paths import OUT

V = sp.symbols("N0:5 A0:4 R0:5 s0:4 Y0:4")
QS = ("N", "A", "R", "phi")


@functools.lru_cache
def compiled(p):
    """E_q と、相殺前の項の大きさ。s=φ'/A を独立に置き、φ' = A s として変分する。"""
    v = sp.Symbol("v")
    N, A, R, f = (sp.Function(n)(v) for n in "NARF")             # F=φ'
    th = m.image(p)
    # Y(v) は X から決まる従属変数。偏微分では dY/dX を使う
    n0, n1, n2, a0, a1, r0, r1, r2, f0, f1 = z = sp.symbols("n0 n1 n2 a0 a1 r0 r1 r2 f0 f1")
    Y = sp.Function("Y")(v)
    L = m.lagrangian(th, N, A, R, f/A, Y, v)                      # L に Y' は現れない
    jet = [(sp.diff(N, v, 2), n2), (sp.diff(N, v), n1), (N, n0), (sp.diff(A, v), a1), (A, a0),
           (sp.diff(R, v, 2), r2), (sp.diff(R, v), r1), (R, r0), (sp.diff(f, v), f1), (f, f0), (Y, m.y)]
    L = L.doit().subs(jet)
    X = -f0**2/a0**2/2
    dXy = sp.diff(th["X"], m.y)
    par = [sp.diff(L, q) + sp.diff(L, m.y)/dXy*sp.diff(X, q) for q in z]
    return sp.lambdify((*z, m.y, m.al, m.k), par, "mpmath", cse=True)


def fields(bg, l, ext):
    """l>0 は右側の解、l<0 は延長。戻り値は N,A,R,φ' の関数。"""
    def f(x):
        q = abs(x)
        r = mp.sqrt(bg.r0**2 + q*q)
        u = bg.u(r)
        sgn = 1 if (x > 0 or ext == "E2") else -1                  # φ'(-l) = -φ'(l) (偶), +φ'(l) (奇)
        return u, q/(r*u*mp.sqrt(bg.wi(r))), r, sgn*q/r*bg.phi_r(r)
    return f


def residual(bg, l, ext, p):
    f, F = fields(bg, l, ext), compiled(p)
    T = lambda i, x, n: [c*mp.factorial(j) for j, c in enumerate(mp.taylor(lambda t: f(t)[i], x, n))]
    memo = {}

    def par(x):
        if x not in memo:
            n, a, r, g = T(0, x, 2), T(1, x, 1), T(2, x, 2), T(3, x, 1)
            rr = r[0]
            yy = (1 - bg.u(rr))/(mp.sqrt(2)*rr)
            memo[x] = F(*n, *a, *r, *g, yy, bg.a, bg.k)
        return memo[x]
    h = mp.mpf(10)**(-mp.mp.dps//6)*abs(l)                         # 6次の中心差分
    c1 = [mp.mpf(3)/4, -mp.mpf(3)/20, mp.mpf(1)/60]
    c2 = [mp.mpf(3)/2, -mp.mpf(3)/20, mp.mpf(1)/90]
    d1 = lambda i: sum(c*(par(l + j*h)[i] - par(l - j*h)[i]) for j, c in enumerate(c1, 1))/h
    d2 = lambda i: (sum(c*(par(l + j*h)[i] + par(l - j*h)[i]) for j, c in enumerate(c2, 1)) - mp.mpf(49)/18*par(l)[i])/h**2
    z = par(l)
    t = dict(N=(z[0], -d1(1), d2(2)), A=(z[3], -d1(4), 0), R=(z[5], -d1(6), d2(7)), phi=(-d1(8), d2(9)))
    return {q: (sum(c), max(abs(x) for x in c)) for q, c in t.items()}


PARAMS = [("0.3", "0.4"), ("0.05", "0.2"), ("1.5", "0.6"), ("0.3", "0.8")]
POINTS = ["0.01", "0.5", "1.5"]


def job_residual(dps):
    rows = []
    mp.mp.dps = dps
    for ip, (a, lam) in enumerate(PARAMS):
        bg = m.BG(a, lam)
        for lt in (POINTS + ["6"] if ip == 0 else ["0.5"]):
            for case, l, ext, p in [("right", 1, "E1", 3), ("E1_left", -1, "E1", 3), ("E2_left", -1, "E2", 3)] + (
                    [("right_printed", 1, "E1", 5), ("E1_left_printed", -1, "E1", 5), ("E2_left_printed", -1, "E2", 5)] if ip == 0 else []):
                L = l*mp.mpf(lt)
                for q, (e, sc) in residual(bg, L, ext, p).items():
                    rows.append(dict(alpha=a, lam=lam, l=mp.nstr(L, 6), case=case, eq=q, dps=dps, residual=mp.nstr(e, 15),
                                     max_term=mp.nstr(sc, 6), rel=mp.nstr(abs(e)/sc if sc else 0, 6),
                                     closed_form=mp.nstr(bg.E2N(L), 15) if case == "E2_left" and q == "N" else ""))
    with open(OUT/f"residual_dps{dps}.csv", "w", newline="", encoding="utf8") as g:
        c = csv.DictWriter(g, rows[0].keys())
        c.writeheader()
        c.writerows(rows)
    return rows


def job_misc():
    mp.mp.dps = 40
    out = {}
    bg = m.BG("0.3", "0.4")
    r0, lam = bg.r0, bg.lam
    f1 = bg.phi_r(r0)
    # φ = ∫ (l/r) φ_r dl = Φ(q), q=l^2、dΦ/dq = φ_r/(2r)
    dq = mp.taylor(lambda q: bg.phi_r(mp.sqrt(r0**2 + q))/(2*mp.sqrt(r0**2 + q)), mp.mpf(0), 3)
    ser = [dq[i]/(i + 1) for i in range(4)]                       # l^2, l^4, l^6, l^8
    quad = lambda l: mp.quad(lambda x: x/mp.sqrt(r0**2 + x*x)*bg.phi_r(mp.sqrt(r0**2 + x*x)), [0, l])
    out["phi_series"] = [float(c) for c in ser]
    out["phi1"], out["phi1_formula"] = float(f1), float(lam/(r0*(lam - 1)))
    out["phi_series_err"] = [(float(l), float(abs(quad(mp.mpf(l)) - ser[0]*mp.mpf(l)**2 - ser[1]*mp.mpf(l)**4))) for l in ("0.4", "0.2", "0.1")]
    q = mp.mpf("1e-12")
    F = lambda l: (lambda r: bg.u(r)**2*bg.wi(r)*r*r/l**2)(mp.sqrt(r0**2 + l*l))
    F0 = bg.u(r0)**2*(lam + bg.ru_r(r0))/(2*lam)
    out["F0"], out["F0_limit_err"] = float(F0), float(abs(F(q) - F0))
    # X の直接計算と写像からの X
    Xc = []
    for l in ("1e-3", "0.1", "1", "2.5"):
        l = mp.mpf(l)
        r = mp.sqrt(r0**2 + l*l)
        direct = -F(l)*(l/r*bg.phi_r(r))**2/2
        yy = (1 - bg.u(r))/(mp.sqrt(2)*r)
        Xc.append(dict(l=float(l), direct=float(direct), mapped=float(-yy**2*(1 - bg.k*yy)), diff=float(abs(direct + yy**2*(1 - bg.k*yy)))))
    out["X"] = Xc
    # 印刷された一次項の場:-X(0) = F0 φ1²/2 と、実数枝の上限 4/(27 k²)
    out["printed_mX0"] = float(F0*f1**2/2)
    out["mX_max"] = float(4/(27*bg.k**2))
    out["dom_scan"] = min(float((m.BG(M := a, L).u(m.BG(a, L).r0)**2*(mp.mpf(L) + m.BG(a, L).ru_r(m.BG(a, L).r0))/(2*mp.mpf(L)))/(4*(1 - mp.mpf(L))**2/27))
                          for L in (.05, .2, .5, .8, .95) for a in [f/(L*(2 - L))**3 for f in (1e-6, .3, .9, .999999)])
    rs = mp.findroot(lambda r: bg.wi(r) - mp.mpf(1)/3, 1.2*r0)
    out.update(r0=float(r0), rstar=float(rs), lstar=float(mp.sqrt(rs**2 - r0**2)), b1=float(bg.b1))
    # 残差の符号:許容域と小さい根の枝
    grid = []
    for i in range(1, 20):
        L = mp.mpf(i)/20
        for j in range(1, 21):
            b = m.BG(mp.mpf(j)/20/(L*(2 - L))**3, L)
            for x in (mp.mpf(1), 1.05, 1.5, 4):
                r = b.r0*x
                u, S = b.u(r), b.S(r)
                grid.append(float((3*(1 + u) - (1 - u)*S)/(6*u)))
    out["bracket_over_6u_min"] = min(grid)
    out["grid_n"] = len(grid)
    # 小さい根:λ=0.7, S0=6
    L, S0 = mp.mpf("0.7"), mp.mpf(6)
    h0 = (1 - L)**2
    ar = (S0 - 1)/(2*(1 - h0))
    M = (S0**2 - 1)/(8*ar)
    a = ar/M**2
    b = m.BG(a, L, root=-1)
    br = lambda r: 3*(1 + b.u(r)) - (1 - b.u(r))*b.S(r)
    zr = mp.findroot(br, (b.r0*1.001, b.r0*1.5), solver="anderson")
    rmin = (b.a)**(mp.mpf(1)/3)
    out["minus_root"] = dict(alpha=float(a), lam=.7, r0=float(b.r0), r0_expected=float(1/M), S0=float(b.S(b.r0)), u0=float(b.u(b.r0)),
                             zero_r=float(zr), bracket_r0=float(br(b.r0)), bracket_2r0=float(br(2*b.r0)), h_min=float(b.u(rmin)**2),
                             wi_min=float(min(b.wi(b.r0*(1 + mp.mpf(i)/200)) for i in range(1, 2000))),
                             other_eq_at_zero={q: mp.nstr(e, 8) for q, (e, _) in residual(b, -mp.sqrt(zr**2 - b.r0**2), "E2", 3).items()})
    # λ の端点:proper 密度の残差 E_N/Abar(喉)
    d = lambda b: 16*b.a*b.u(b.r0)*(1 - b.u(b.r0))**2*(3*(1 + b.u(b.r0)) - (1 - b.u(b.r0))*b.S(b.r0))/(b.r0**2*b.S(b.r0))
    out["throat_density"] = [dict(lam=float(L), value=float(d(m.BG(".3", L)))) for L in ("1e-3", "1e-2", "0.1", "0.4", "0.9", "0.99", "0.999")]
    (OUT/"misc.json").write_text(json.dumps(out, indent=1, ensure_ascii=False), encoding="utf8")
    return out


def job_throat():
    """handoff_B 用:喉の両側での運動量 P_q=∂L/∂q'-(∂L/∂q'')'、Q_q=∂L/∂q''。作用から直接求め、閉形式と比べる。"""
    mp.mp.dps = 60
    out = []
    F = compiled(3)
    for a, lam in PARAMS:
        bg = m.BG(a, lam)
        r0, u0 = bg.r0, 1 - bg.lam
        ur, q = bg.ru_r(r0)/r0, bg.a*bg.lam**2/r0**2
        e = 2*bg.a*bg.lam*u0/r0**2
        k = 16*bg.a*bg.lam/r0*u0**2*ur
        base = 4*u0**2*(1 + 2*q) + 4*r0*u0*ur*(1 + 2*q)
        cf = dict(right=(4*r0*u0*(1 + 2*q + e), base + k), E1=(-4*r0*u0*(1 + 2*q + e), -base - k), E2=(-4*r0*u0*(1 + 2*q - e), -base + k))
        for case, sg, ext in (("right", 1, "E1"), ("E1", -1, "E1"), ("E2", -1, "E2")):
            l = sg*mp.mpf("1e-9")
            f = fields(bg, l, ext)

            def par(x):
                T = lambda i, n: [c*mp.factorial(j) for j, c in enumerate(mp.taylor(lambda t: f(t)[i], x, n))]
                g = T(2, 2)
                return F(*T(0, 2), *T(1, 1), *g, *T(3, 1), (1 - bg.u(g[0]))/(mp.sqrt(2)*g[0]), bg.a, bg.k)
            h, z = abs(l)*mp.mpf("1e-10"), par(l)
            hi, lo = par(l + h), par(l - h)
            d = lambda i: (hi[i] - lo[i])/(2*h)
            P = dict(N=z[1] - d(2), R=z[6] - d(7), phi=z[8] - d(9), A=z[4])
            out.append(dict(alpha=a, lam=lam, side=case, l=float(l), **{"P_" + q_: float(v) for q_, v in P.items()},
                            Q_N=float(z[2]), Q_R=float(z[7]), Q_phi=float(z[9]), P_N_closed=float(cf[case][0]), P_R_closed=float(cf[case][1])))
    (OUT/"throat.json").write_text(json.dumps(out, indent=1), encoding="utf8")
    return out


if __name__ == "__main__":
    if sys.argv[1] == "throat":
        print(*job_throat(), sep="\n")
    elif sys.argv[1] == "misc":
        print(json.dumps(job_misc(), indent=1))
    else:
        for r in job_residual(int(sys.argv[1])):
            if r["l"] in ("0.5", "-0.5") and r["alpha"] == "0.3":
                print(r)
