"""縮約作用での計算:有限作用差、発散係数、極限順序、対照。"""
import csv
import sys

import mpmath as mp
import numpy as np

from core import BG, OUT, L2, bg_arrays, dS, formal, nodes, save, test_fn, Ls

PAR = [(".3", ".4"), (".05", ".2"), ("1.5", ".6"), (".3", ".8")]
E0, E1, E2 = (1, 0, 0), (0, 1, 0), (0, 0, 1)


def lapse():
    """N 変分:有限振幅の作用差。精度、幅、振幅、パラメータを変える。"""
    rows = []
    for a, lam in PAR:
        bg = BG(a, lam)
        for L in (1.0, .4):
            for s in (.1, -.1, 1e-3, -1e-3):
                q = dS(bg, {"N": E0}, s, L)/s
                rows.append(dict(alpha=a, lam=lam, L=L, s=s, quotient=q, predicted=float(-2*bg.PN), diff=q + 2*float(bg.PN)))
    # 多倍長。積分点数を増やす
    prec = []
    for dps, n in ((20, 24), (20, 48), (35, 48), (35, 96)):
        mp.mp.dps = dps
        bg = BG(".3", ".4")
        x, w = np.polynomial.legendre.leggauss(n)
        # 節点を多倍長で磨く
        X = [mp.findroot(lambda t: mp.legendre(n, t), mp.mpf(float(t))) for t in x[n//2:]]
        dP = [n*(t*mp.legendre(n, t) - mp.legendre(n - 1, t))/(t*t - 1) for t in X]
        X, W = X + [-t for t in X], [2/((1 - t*t)*d*d) for t, d in zip(X, dP)]*2
        tot = mp.mpf(0)
        s = mp.mpf("0.1")
        for t, ww in zip(X, W):
            l = (t + 1)/2
            J = bg.jet(l)
            f = test_fn(l, 1, (1, 0, 0), mp)
            arg = lambda e: (*(J[0][j] + e*f[j] for j in range(3)), J[1][0], J[1][1], *J[2], J[3][0], J[3][1], bg.a, bg.k)
            tot += ww*(L2(*arg(s), lib=mp, it=9) - L2(*arg(0), lib=mp, it=9))      # 左右対称なので片側×2、幅 1/2 と打ち消す
        prec.append(dict(dps=dps, nodes=n, quotient=mp.nstr(tot/s, 25), predicted=mp.nstr(-2*bg.PN, 25), diff=mp.nstr(tot/s + 2*bg.PN, 5)))
    mp.mp.dps = 30
    with open(OUT/"lapse_precision.csv", "w", newline="", encoding="utf8") as g:
        c = csv.DictWriter(g, prec[0].keys())
        c.writeheader()
        c.writerows(prec)
    save("lapse", dict(rows=rows, precision=prec))


def directions():
    """許容方向ごとの差分商と形式的変分 I(v)。"""
    bg = BG(".3", ".4")
    PN, PR = float(bg.PN), float(bg.PR)
    rows = []
    for name, v, pred in [("N 値", {"N": E0}, -2*PN), ("N 傾き", {"N": E1}, 0), ("N 曲率", {"N": E2}, 0),
                          ("R 値(傾き0)", {"R": E0}, -2*PR), ("R 曲率", {"R": E2}, 0), ("A 値", {"A": E0}, 0), ("A 傾き", {"A": E1}, 0),
                          ("φ 値(傾き0)", {"phi": E0}, 0), ("φ 曲率", {"phi": E2}, 0),
                          ("N,A,R,φ 混合", {"N": (.7, .5, .2), "A": (.4, -.3, .1), "R": (.6, 0, .5), "phi": (.3, 0, -.05)}, -2*(.7*PN + .6*PR))]:
        q = {s: dS(bg, v, s)/s for s in (1e-2, -1e-2, 1e-3, -1e-3, 1e-4, -1e-4)}
        rows.append(dict(name=name, predicted=pred, formal=formal(bg, v), plus={str(s): q[s] for s in q if s > 0}, minus={str(s): q[s] for s in q if s < 0}, D=(q[1e-4] + q[-1e-4])/2))
    off = []                                                   # 滑らかな背景(喉を含まない台)の対照
    lp, w = nodes(1.5, 120, .5)
    z = 2*(lp - .5) - 1
    J = bg_arrays(bg, lp)
    from core import bump
    b, b1, b2 = bump(z)
    eta = (b, 2*b1, 4*b2)
    base = (J[:, 0, 0], J[:, 0, 1], J[:, 0, 2], J[:, 1, 0], J[:, 1, 1], J[:, 2, 0], J[:, 2, 1], J[:, 2, 2], J[:, 3, 0], J[:, 3, 1])
    idx = dict(N=(0, 1, 2), A=(3, 4), R=(5, 6, 7), phi=(None, 8, 9))
    for q, ix in idx.items():
        def S(s):
            arg = list(base)
            for j, i in enumerate(ix):
                if i is not None:
                    arg[i] = arg[i] + s*eta[j]*(.05 if q == "phi" else 1)
            return L2(*arg, bg.fa, bg.fk)
        off.append(dict(var=q, D=float(np.sum(w*(S(1e-4) - S(-1e-4))))/2e-4))
    save("directions", dict(rows=rows, off_throat=off))


def log_div():
    """R'(0)≠0 の対数発散。(1/s²)ΔS_cut の log(1/ρ) に対する傾きを解析値 2C(ρ'(0))² と比べる。"""
    out = []
    for a, lam in PAR:
        bg = BG(a, lam)
        L = .8
        for s in (.05, -.05):
            for c in ((0, 1, 0), (1, 1, 0)):
                vals = []
                for j in range(2, 7):                              # 区間 [10^-(j+1), 10^-j] を対数座標で積分
                    t, wt = nodes(np.log(10.), 24)
                    lp = 10.**(-j - 1)*np.exp(t)
                    d = sum(Ls(bg, e*lp, {"R": c}, s, L) - Ls(bg, e*lp, {}, 0, L) for e in (1, -1))
                    vals.append(float(np.sum(wt*lp*d))/np.log(10.))
                slope = float(c[1]/L)
                out.append(dict(alpha=a, lam=lam, s=s, value0=c[0], slope0=slope, per_log=[x/s**2 for x in vals], predicted=float(2*bg.C)*slope**2))
    save("logdiv", out)


def moved():
    """φ'(0)≠0 の摂動:零点が ℓc へ動き、そこで R'(ℓc)≠0 になる。"""
    bg = BG(".3", ".4")
    L, out = 1.0, []
    c, r0, u0 = float(bg.cphi), float(bg.r0), float(bg.u0)
    for s in (2e-3, -2e-3, 1e-3):
        def dphi(l):
            J = bg.jet(mp.mpf(l))
            t = test_fn(mp.mpf(l), 1, (0, 1, 0), mp)
            return J[3][0] + s*t[1]
        lc = float(mp.findroot(dphi, (-s/c, -s/c*1.01), solver="secant"))
        N2 = float(bg.ur0/bg.r0)
        pred = 8*bg.fa*float(bg.lam)/r0*N2*lc**3*u0**2              # φ'<0 の側 (x>0) での 1/x² の係数
        coef = []
        for x in (1e-4*abs(lc), 1e-3*abs(lc)):
            v = [x*x*float(Ls(bg, np.array([lc + e*x]), {"phi": (0, 1, 0)}, s, L)[0]) for e in (1, -1)]
            coef.append(v)
        # 喉 ℓ=0 だけを |ℓ|<ρ で切ると ρ>|ℓc| の間は発散が見えない
        naive = []
        for rho in (4*abs(lc), 2*abs(lc), 1.1*abs(lc), 1.01*abs(lc)):
            naive.append(dict(rho_over_lc=rho/abs(lc), value=formal_cut(bg, {"phi": (0, 1, 0)}, s, L, rho)))
        out.append(dict(s=s, lc=lc, lc_linear=-s/c, Rprime_lc=lc/np.sqrt(r0**2 + lc**2), coef_x2=coef, predicted=pred, naive=naive))
    save("moved", out)


def formal_cut(bg, v, s, L, rho):
    tot = 0.
    for e in (1, -1):
        t, w = nodes(np.log(L/rho), 200)
        lp = rho*np.exp(t)
        lp = np.minimum(lp, L*(1 - 1e-12))
        tot += float(np.sum(w*lp*(Ls(bg, e*lp, v, s, L) - Ls(bg, e*lp, {}, 0, L))))
    return tot/s


def curve():
    """接条件 ρ'(0)/R''(0)=ψ'(0)/φ''(0) を満たす方向。直線では作用が有限でなく、曲線(微分同相+許容変分)では有限。"""
    bg = BG(".3", ".4")
    L = 1.0
    lp, w = nodes(L, 120)
    ls, wl = np.concatenate([-lp[::-1], lp]), np.concatenate([w[::-1], w])
    xi = lambda l: .5*mp.exp(1 - 1/(1 - l*l)) if abs(l) < 1 else mp.mpf(0)
    rho = lambda l: xi(l)*2*mp.mpf(".6")
    r0 = float(bg.r0)

    def comp(l, s):
        """u_s(l) = φ_s^*(u0 + s(0,0,ρ,0)) の jet。"""
        X = lambda t: t + s*xi(t)
        F = [lambda t: bg.fields(X(t))[0], lambda t: bg.fields(X(t))[1]*(1 + s*mp.diff(xi, t)), lambda t: bg.fields(X(t))[2] + s*rho(X(t)),
             lambda t: bg.fields(X(t))[3]*(1 + s*mp.diff(xi, t))]
        return F
    res = []
    for s in (1e-2, -1e-2, 2e-3, -2e-3):
        # 作用は微分同相で不変。ℓ=0 が臨界点に来る座標 X で積分する
        q = dS(bg, {"R": (.6, 0, 0)}, s, L)/s
        # 直線経路で残る R'(ℓc)
        lin_phi = lambda l: bg.fields(l)[3] + s*mp.diff(lambda t: xi(t)*bg.fields(t)[3], l)
        lc = mp.findroot(lin_phi, (mp.mpf(-s*.5), mp.mpf(-s*.51)), solver="secant")
        Rp = mp.diff(lambda t: bg.fields(t)[2] + s*(xi(t)*t/bg.fields(t)[2] + rho(t)), lc)
        res.append(dict(s=s, D_curve=q, predicted=float(-2*bg.PR*mp.mpf(".6")), lc=float(lc), Rprime_lc_linear=float(Rp), Rprime_over_s2=float(Rp/s**2)))
    # 微分同相不変性の直接確認:同じ s で引き戻した配位の作用
    s = 1e-2
    chk = 0.
    for side in (1, -1):
        # 臨界点 X(l)=0 で区間を分ける
        l0 = float(mp.findroot(lambda t: t + s*xi(t), 0))
        a_, b_ = (l0, L) if side > 0 else (-L, l0)
        x, ww = np.polynomial.legendre.leggauss(60)
        xs = a_ + (b_ - a_)*(x + 1)/2
        for l, wt in zip(xs, ww*(b_ - a_)/2):
            F = comp(mp.mpf(l), s)
            J = [[c*mp.factorial(j) for j, c in enumerate(mp.taylor(f, mp.mpf(l), 2))] for f in F]
            val = L2(*J[0], J[1][0], J[1][1], *J[2], J[3][0], J[3][1], bg.a, bg.k, lib=mp, it=8)
            chk += wt*float(val)
    lsx, wx = nodes(L, 120)
    base = float(sum(np.sum(wx*Ls(bg, e*lsx, {}, 0, L)) for e in (1, -1)))
    save("curve", dict(rows=res, pulled_back_quotient=(chk - base)/s))


def limits():
    """ΔS_ε(s,ε)/s の表と、正則化ごとの極限。"""
    bg = BG(".3", ".4")
    L = .8
    eps = [1e-2, 1e-3, 1e-4, 1e-5]

    def quot(v, s, e, reg):
        """ε の尺度を分けて積分。"""
        ed = [0, e, 10*e] + [x for x in (1e-3, 1e-2, .1) if x > 11*e] + [L]
        tot = 0.
        for lo, hi in zip(ed[:-1], ed[1:]):
            lp, w = nodes(hi, 60, lo)
            for sg in (1, -1):
                if s == 0:
                    tot += float(np.sum(w*Ls(bg, sg*lp, v, 1e-30j, L, eps=e, reg=reg).imag))/1e-30
                else:
                    tot += float(np.sum(w*(Ls(bg, sg*lp, v, s, L, eps=e, reg=reg) - Ls(bg, sg*lp, {}, 0, L, eps=e, reg=reg))))/s
        return tot
    slope = (1, 1, 0)
    tab = [dict(reg=r, s=s, eps=e, value=quot({"R": slope}, s, e, r)) for r in ("I", "II") for s in (0, 1e-1, 1e-2, 1e-3) for e in eps]
    deps = [dict(reg=r, var=q, eps=e, value=quot({q: E0}, 0, e, r)) for r in ("I", "II") for q in ("N", "R", "phi", "A") for e in eps]
    # III:種の作用に Abar=A√(w²+ε²) を代入(種の一階形)。N 変分
    a, k = bg.fa, bg.fk

    def PNseed(l, e):
        J = bg_arrays(bg, l)
        A, R, R1, p1 = J[:, 1, 0], J[:, 2, 0], J[:, 2, 1], J[:, 3, 0]
        r = R
        u = J[:, 0, 0]
        w2 = 1 - k/np.sqrt(2)*(1 - u)/r
        Ab = A*np.sqrt(w2 + e*e)
        s, d = p1/Ab, R1/Ab
        V = 2 + 2*d*d + 2*a*s**4*R**2 - 4*a*s*s + 4*a*s*s*d*d - 16/3*a*s**3*R*d
        return 4*R*d + 8*a*R*d*s*s - 8/3*a*s**3*R**2 + 8*a*s*(1 - d*d), Ab*V
    three = []
    for e in eps:
        ed, tot = [0, e, 10*e, 100*e, .1, L] if e < 1e-3 else [0, e, 10*e, L], 0.
        for lo, hi in zip(ed[:-1], ed[1:]):
            lp, w = nodes(hi, 80, lo)
            for sg in (1, -1):
                t = test_fn(sg*lp, L, E0)
                p, V = PNseed(sg*lp, e)
                tot += float(np.sum(w*(t[1]*p + t[0]*V)))
        three.append(dict(eps=e, value=tot))
    PNs = 4*bg.r0*bg.u0 + bg.a/bg.r0*(-8*bg.lam**2 + mp.mpf(8)/3*bg.lam**3)
    save("limits", dict(slope=1/L, table=tab, D_eps=deps, III=three, III_predicted=float(-2*PNs), I_formal=float(-2*bg.PR), twoC=float(2*bg.C), PN=float(bg.PN), PR=float(bg.PR)))


def controls():
    """積分と微分が交換できない既知の積分と、分布微分の対照。"""
    F = lambda s: mp.quad(lambda x: s**3/x**2*mp.exp(-s*s/x), [0, s*s/10, s*s, min(1, 30*s*s), 1]) if s else mp.mpf(0)
    ex = [dict(s=s, quotient=float(F(mp.mpf(s))/s), exact=float(mp.exp(-mp.mpf(s)**2))) for s in (.1, .01, -.01)]
    # 流束 sgn(l) f(l):喉を除いた古典微分の積分と分布微分
    bg = BG(".3", ".4")
    c0, c1 = -8*bg.a/(3*bg.b1**3), 4*bg.a/bg.b1
    f0 = c0*bg.u0*bg.r0**2 + 2*c1*bg.u0
    mpf = lambda l: mp.exp(1 - 1/(1 - l*l))*(c0*bg.fields(l)[0]*bg.fields(l)[2]**2 + 2*c1*bg.fields(l)[0]) if abs(l) < 1 else mp.mpf(0)
    cl = 2*mp.quad(lambda l: mp.diff(mpf, l), [mp.mpf("1e-12"), .5, .95, .999])
    # 時間依存の φ 変分:喉で X>0
    a0 = bg.fields(mp.mpf("1e-9"))
    tw = [dict(s=s, X_throat=float((s*1.0)**2/(2*a0[0]**2))) for s in (1e-2, 1e-3)]
    save("controls", dict(noncommuting=ex, formal_derivative=0.0, flux_classical=float(cl), flux_expected=float(-2*f0), flux_distribution=0.0, time_dep=tw))


def first_order(bg, ls, v, s, L):
    """本文の一階形 (dB/dl を除く)。"""
    J = bg_arrays(bg, ls)
    f = {q: [J[:, i, 0], J[:, i, 1]] for i, q in enumerate(("N", "A", "R"))}
    p = J[:, 3, 0]
    for q, c in v.items():
        t = test_fn(ls, L, c)
        if q == "phi":
            p = p + s*t[1]
        else:
            f[q] = [f[q][0] + s*t[0], f[q][1] + s*t[1]]
    (N, N1), (A, _), (R, R1) = f["N"], f["A"], f["R"]
    a, k = bg.fa, bg.fk
    X = -p*p/A**2/2
    y = 1/k + 0*X
    for _ in range(40):
        y = y - (y*y*(1 - k*y) + X)/(2*y - 3*k*y*y)
    w, sg = np.sqrt(-X)/y, np.sign(p)
    S, S0, d = sg*np.sqrt(2)*y, sg*np.sqrt(2)/k, R1/A/w
    q = 1 + 2*a*S*S
    return N1*(4*q*R*d - 8*a*S*d*d - 8/3*a*(S**3 - S0**3)*R*R + 8*a*(S - S0)) \
        + N*A*w*(2*(1 - 2*a*S*S) + 2*a*S**4*R*R + 2*q*d*d) - 16/3*a*(S**3 - S0**3)*N*R*R1


def first():
    """喉を含む有限振幅の変形で、一階形と二階の作用の差。

    φ' に新しい零点ができる振幅では作用そのものが発散する(α=0.05, λ=0.2, s=-0.02 で実際に起きた)。零点が増えないことを確かめる。"""
    v, m = {"N": (.5, .4, .1), "A": (.3, .2, 0), "R": (.6, 0, -.4), "phi": (.2, 0, .03)}, 0.
    lp, w = nodes(1., 120)
    for a, lam in PAR:
        bg = BG(a, lam)
        for s in (.004, -.004):
            for e in (1, -1):
                p = bg_arrays(bg, e*lp)[:, 3, 0] + s*test_fn(e*lp, 1., v["phi"])[1]
                assert np.all(e*p < 0), "φ' に新しい零点"
            one = sum(np.sum(w*(first_order(bg, e*lp, v, s, 1.) - first_order(bg, e*lp, {}, 0, 1.))) for e in (1, -1))
            m = max(m, abs(float(one) - dS(bg, v, s)))
    save("first_order", dict(diff=m))


JOBS = dict(first=first, lapse=lapse, directions=directions, logdiv=log_div, moved=moved, curve=curve, limits=limits, controls=controls)
if __name__ == "__main__":
    mp.mp.dps = 30
    JOBS[sys.argv[1]]()
