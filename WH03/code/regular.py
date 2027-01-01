"""理論の正則化による直接積分(倍精度、背景は固定して理論関数だけを滑らかにする)。

I  : w → sqrt(w^2+ε^2)          (像の共変作用の G_i, F_i の中で)
II : w → (w^4+ε^4)^{1/4}        (同上)
III: 種の作用に Abar=A sqrt(w^2+ε^2) を代入(二階微分を落とさない生の形。正則なディスフォーマル写像の族)
raw: III で ε=0 とし、喉の点を除いて積分したもの(超関数部分を落とした場合)
"""
import functools

import numpy as np
import sympy as sp

import pathB as B
import theory as th

g, e_ = sp.symbols("g eps", positive=True)


@functools.lru_cache
def table(kind):
    y, al, b1 = th.y, th.al, th.b1
    k = sp.sqrt(2)*b1
    s2 = sp.sqrt(2)
    if kind == "III":
        fs = th.seed_functions()
        out = []
        for f in B.FN:
            e = fs[f]
            for j in range(3):
                out.append(e)
                e = sp.diff(e, y)/(-2*y)
        return sp.lambdify((y, al), out, "numpy", cse=True)
    wv = sp.Symbol("wv", positive=True)
    gs = sp.sqrt(wv**2 + e_**2) if kind == "I" else (wv**4 + e_**4)**sp.Rational(1, 4)
    F = dict(G2=8*al*y**4*g, G3=-32*al/k**2*(g - g**3/3), G4=(1 - 4*al*y**2)*g, G5=-8*al*sp.log((1 - g)/(1 + g)),
             F4=b1*(1 - 2*k*y)*(4*al*y**2 + 1)/(2*s2*y**3*(3*k*y - 2)*g**5),
             F5=-s2*al*b1*(1 - 2*k*y)/(3*y**3*(3*k*y - 2)*g**7))
    # d/dX = [∂_y + ∂_w (-k/2w)]/(y(3ky-2))
    d = lambda e: (sp.diff(e, y) + sp.diff(e, wv)*(-k/(2*wv)))/(y*(3*k*y - 2))
    out = []
    for f in B.FN:
        e = F[f].subs(g, gs)
        for j in range(3):
            out.append(e)
            e = d(e)
    return sp.lambdify((y, al, b1, wv, e_), out, "numpy", cse=True)


@functools.lru_cache
def npart():
    pa = B.partials()
    keys = list(pa)
    return keys, sp.lambdify(list(B.V) + B.FS, [pa[q] for q in keys], "numpy", cse=True)


def tests(name, l, L):
    """試験関数 (f,f',f'')。even: f(0)=1,f'(0)=0 / odd: f(0)=0,f'(0)=1。poly は C^5、smooth は C^∞。"""
    z = l/L
    shape, par = name.split("-")
    if shape == "poly":
        n = 8
        b, b1, b2 = (1-z*z)**n, -2*n*z*(1-z*z)**(n-1)/L, (-2*n*(1-z*z)**(n-1) + 4*n*(n-1)*z*z*(1-z*z)**(n-2))/L**2
    else:
        q = 1/(1 - z*z)
        b = np.exp(1 - q)
        q1, q2 = 2*z*q*q/L, (2*q*q + 8*z*z*q**3)/L**2
        b1, b2 = -q1*b, (q1*q1 - q2)*b
    return (b, b1, b2) if par == "even" else (l*b, b + l*b1, 2*b1 + l*b2)


def fields_np(a, lam, l, sol="BCK"):
    """N,A,R,φ' とその微分、w。すべて解析式を r で微分し、l へ連鎖律。喉での桁落ちを避けるため
    W^{-1}/l^2 は r-r0=l^2/(r+r0) を使って計算する。"""
    r0 = (1 + np.sqrt(1 - a*lam**3*(2-lam)**3))/(lam*(2-lam))
    r = np.sqrt(r0*r0 + l*l)
    S = np.sqrt(1 + 8*a/r**3)
    S1 = -12*a/(r**4*S)
    S2 = 48*a/(r**5*S) - S1*S1/S
    # h-1 = r^2/(2a)(1-S) = -4/(r(1+S))
    h1m = -4/(r*(1+S))
    h = 1 + h1m
    hp = r/a*(1-S) - r*r/(2*a)*S1
    hpp = (1-S)/a - 2*r/a*S1 - r*r/(2*a)*S2
    u = np.sqrt(h)
    u1 = hp/(2*u)
    u2 = hpp/(2*u) - hp**2/(4*u**3)
    b1 = r0/lam
    psi = h1m/(1+u)/r                                     # (u-1)/r
    p1 = (u1 - psi)/r
    Wi = 1 + b1*psi
    small = np.abs(l) < 1e-2
    dr = l*l/(r+r0)
    if np.any(small):                                     # W^{-1}(r)= ∫ b1 psi' dr を 6 点 Gauss で
        x, wx = np.polynomial.legendre.leggauss(6)
        acc = np.zeros_like(l)
        for xi, wi in zip(x, wx):
            rr = r0 + dr*(xi+1)/2
            SS = np.sqrt(1+8*a/rr**3)
            hh = 1 - 4/(rr*(1+SS))
            uu = np.sqrt(hh)
            hhp = rr/a*(1-SS) + 6/(rr**2*SS)
            acc += wi/2*(hhp/(2*uu) - (uu-1)/rr)/rr
        Wi = np.where(small, b1*acc*dr, Wi)
    W1 = b1*p1
    rl, rll = l/r, r0**2/r**3
    N = (u, u1*rl, u2*rl**2 + u1*rll)
    # A=(l/r)/(u sqrt(Wi)); q=Wi r^2/l^2 は滑らか
    q = Wi*r*r/(l*l)
    q1 = (W1*r*r + 2*r*Wi)*rl/(l*l) - 2*q/l
    A = 1/(u*np.sqrt(q))
    A1 = A*(-u1*rl/u - q1/(2*q))
    ph = psi/u*rl
    ph1 = (p1/u - psi*u1/u**2)*rl**2 + psi/u*rll
    w = np.sqrt(Wi)
    return dict(N=N, A=(A, A1), R=(r, rl, rll), p=(ph, ph1), w=w, wl=W1*rl/(2*w), y=-psi/np.sqrt(2), b1=b1, r0=r0, k=np.sqrt(2)*b1)


def nodes(L, eps, n):
    """両側対称。l=δ sinh(t) で喉の層を解像。"""
    d = max(eps, 1e-9)
    x, wx = np.polynomial.legendre.leggauss(n)
    T = np.arcsinh(L/d)
    t, wt = T*(x+1)/2, T*wx/2
    l, wl = d*np.sinh(t), wt*d*np.cosh(t)
    return np.concatenate([-l[::-1], l]), np.concatenate([wl[::-1], wl])


def variation(kind, eps, var, test, a=.3, lam=.4, L=1.0, n=200, F=None):
    """δS/δε (L_red, 4π と 1/2κ を除く)。var∈N,R,phi,A。戻り値 (値, ∫|被積分関数|)"""
    l, wl = nodes(L, eps, n)
    f = F(l) if F else fields_np(a, lam, l)
    N, A, R, p = f["N"], f["A"], f["R"], f["p"]
    keys, fun = npart()
    if kind in ("III", "raw"):
        assert var in ("N", "R")                           # Abar, φ を動かさない変分に限る
        ge = np.sqrt(f["w"]**2 + eps**2) if kind == "III" else f["w"]
        ge1 = f["w"]*f["wl"]/ge
        Ab, Ab1 = A[0]*ge, A[1]*ge + A[0]*ge1
        sb = p[0]/Ab
        G = f["Gseed"](sb) if "Gseed" in f else table("III")(np.abs(sb)/np.sqrt(2), a)
        vals = (*N, Ab, Ab1, *R, *p)
    else:
        G = table(kind)(f["y"], a, f["b1"], f["w"], eps)
        vals = (*N, *A, *R, *p)
    G = [np.broadcast_to(np.asarray(x, float), l.shape) for x in G]
    P = dict(zip(keys, fun(*vals, *G)))
    t0, t1, t2 = tests(test, l, L)
    z = {"N": ("N", "N1", "N2"), "R": ("R", "R1", "R2")}.get(var)
    if z:
        I = P[z[0]]*t0 + P[z[1]]*t1 + P[z[2]]*t2
    elif var == "phi":
        I = P["p1"]*t1 + P["p2"]*t2
    else:
        I = P["A"]*t0 + P["A1"]*t1
    return float(np.sum(wl*I)), float(np.sum(wl*np.abs(I)))


def eternal(a=.5, M=3.0, al=-1.0):
    """Babichev ら 2206.11013 の喉(D(φ,X)、r*<r0)。α<0。φ=ln(c/r)。返り値は fields 関数と r0,r*。"""
    from scipy.optimize import brentq
    ab = abs(al)
    S = lambda r: np.sqrt(1 + 8*al*M/r**3 + 8*al**2/r**4)
    fr = lambda r: 1 + r*r/(2*al)*(1 - S(r))
    Af = lambda r: a + np.sqrt(ab)/r
    gr = np.linspace(200*M, 1.2, 400000)
    with np.errstate(invalid="ignore"):
        q0, q1 = fr(gr) - Af(gr), fr(gr) - Af(gr)/2
    def largest(q, h):
        i = np.where(np.sign(q[:-1])*np.sign(q[1:]) < 0)[0]
        return brentq(h, gr[i[0]+1], gr[i[0]], xtol=1e-15, rtol=1e-15) if len(i) else None
    r0 = largest(q0, lambda r: fr(r) - Af(r))
    rs = largest(q1, lambda r: fr(r) - Af(r)/2)
    import mpmath as mp

    def F(l):
        # mpmath のテイラー係数を |l| の Chebyshev 補間ではなく節点ごとに計算(節点数が少ないので十分速い)
        with mp.workdps(40):
            R0 = mp.findroot(lambda r: 1 + r*r/(2*al)*(1 - mp.sqrt(1 + 8*al*M/r**3 + mp.mpf(8)*al**2/r**4)) - a - mp.sqrt(ab)/r, r0)
            ff = lambda r: 1 + r*r/(2*al)*(1 - mp.sqrt(1 + 8*al*M/r**3 + mp.mpf(8)*al**2/r**4))
            Wi = lambda r: (1 - ff(r)/(a + mp.sqrt(ab)/r))/(1 - 1/mp.mpf(a))
            rows = []
            for x in l:
                X = mp.mpf(float(abs(x)))
                R = lambda t: mp.sqrt(R0**2 + t*t)
                nn = mp.taylor(lambda t: mp.sqrt(ff(R(t))), X, 2)
                rr = mp.taylor(R, X, 2)
                aa = mp.taylor(lambda t: t/R(t)/mp.sqrt(ff(R(t))*Wi(R(t))), X, 1)
                ww = mp.taylor(lambda t: mp.sqrt(Wi(R(t))), X, 1)
                pp = mp.taylor(lambda t: -mp.log(R(t)), X, 2)
                s = 1 if x > 0 else -1
                rows.append([float(v) for v in (nn[0], s*nn[1], 2*nn[2], rr[0], s*rr[1], 2*rr[2], aa[0], s*aa[1], ww[0], s*ww[1], s*pp[1], 2*pp[2])])
        c = np.array(rows).T

        def Gseed(sb):
            X = -sb**2/2
            be = -2*al/c[3]**2                              # β e^{2φ}(解の上)
            o, z = np.ones_like(sb), np.zeros_like(sb)
            # G2 の λ 項は λ=β^2/4α。N,R の変分では G2 は値だけ要る
            G2 = -2*(be**2/(4*al)) + 12*be*X + 8*al*X**2
            return [G2, 12*be + 16*al*X, 16*al*o, 8*al*X, 8*al*o, z, 1 - be + 4*al*X, 4*al*o, z,
                    4*al*np.log(np.abs(X)), 4*al/X, -4*al/X**2, z, z, z, z, z, z]
        return dict(N=tuple(c[0:3]), R=tuple(c[3:6]), A=(c[6], c[7]), w=c[8], wl=c[9], p=(c[10], c[11]), Gseed=Gseed)
    return F, r0, rs, float(np.sqrt(fr(r0)))
