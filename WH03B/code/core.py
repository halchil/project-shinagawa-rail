"""WH-03B の核。WH-03 と WH-03A のコードは使わない。倍精度(numpy)と多倍長(mpmath)で同じ式を使う。

像の理論(F5 の分母 y^3)、喉側の枝、w=√(-X)/y ≥0。k=√2 b1。
正則化:I  w→√(w²+ε²)、II w→(w⁴+ε⁴)^{1/4}。理論関数 G_i(X), F_i(X) だけを変え、G_iX は変えた関数の微分にする。
"""
import json
import pathlib

import mpmath as mp
import numpy as np

OUT = pathlib.Path(__file__).resolve().parents[1]/"results"
OUT.mkdir(exist_ok=True)


def save(name, obj):
    (OUT/f"{name}.json").write_text(json.dumps(obj, indent=1, ensure_ascii=False), encoding="utf8")


class BG:
    def __init__(self, a, lam):
        self.a, self.lam = mp.mpf(a), mp.mpf(lam)
        c = self.lam*(2 - self.lam)
        self.r0 = (1 + mp.sqrt(1 - self.a*c**3))/c
        self.b1 = self.r0/self.lam
        self.k = mp.sqrt(2)*self.b1
        self.fa, self.fk = float(self.a), float(self.k)
        self.u0 = 1 - self.lam
        S = 1 + 2*self.a*c/self.r0**2
        self.ur0 = (1 - self.u0**2)*(3 - S)/(4*self.u0*S)/self.r0
        q = self.a*self.lam**2/self.r0**2
        self.PN = 4*self.r0*self.u0*(1 + 2*self.a*self.lam/self.r0**2)
        self.PR = 4*self.u0**2*(1 + 2*q) + 4*self.r0*self.u0*self.ur0*(1 + 2*q) + 16*self.a*self.lam/self.r0*self.u0**2*self.ur0
        self.C = 2*self.r0*self.u0**2*(1 + 2*q) + 8*self.a*self.lam*self.u0**2*self.ur0    # L ≈ C R'²/|l|
        self.cphi = -self.lam/(self.r0**2*self.u0)                                          # φ' ≈ cφ l

    def u(self, r):
        return mp.sqrt(1 + r*r/(2*self.a)*(1 - mp.sqrt(1 + 8*self.a/r**3)))

    def fields(self, l):
        """N, A, R, φ' (E1)。偶、偶、偶、奇。"""
        r = mp.sqrt(self.r0**2 + l*l)
        u = self.u(r)
        return u, abs(l)/(r*u*mp.sqrt(1 - self.b1*(1 - u)/r)), r, l/r*(u - 1)/(r*u)

    def jet(self, l, n=2):
        """fields の l 微分 [field][order]。"""
        q = abs(l)
        T = [[c*mp.factorial(j) for j, c in enumerate(mp.taylor(lambda x, i=i: self.fields(x)[i], q, n))] for i in range(4)]
        if l < 0:
            T = [[c*(-1)**(j + (i == 3)) for j, c in enumerate(t)] for i, t in enumerate(T)]
        return T


def theory(X, a, k, lib=np, eps=0, reg="I", it=25):
    """(W, G2,G3,G4,G4X,G5,G5X,F4,F5)。"""
    y = 1/k + 0*X
    for _ in range(it):
        y = y - (y*y*(1 - k*y) + X)/(2*y - 3*k*y*y)
    w = lib.sqrt(-X)/y
    J = 3*k*y - 2
    if reg == "I":
        W = lib.sqrt(w*w + eps**2) if eps else w
        dW = -k/(2*W*y*J)
    else:
        W = (w**4 + eps**4)**0.25
        dW = -k*w*w/(2*W**3*y*J)
    ay = a*y*y
    return (8*ay*y*y*W, -32*a/k**2*(W - W**3/3), (1 - 4*ay)*W, -8*a*W/J + (1 - 4*ay)*dW,
            -8*a*lib.log((1 - W)/(1 + W)), 16*a/(1 - W*W)*dW, k*(1 - 2*k*y)*(1 + 4*ay)/(4*y**3*J*W**5),
            -a*k*(1 - 2*k*y)/(3*y**3*J*W**7))


def L2(N, N1, N2, A, A1, R, R1, R2, p1, p2, a, k, **kw):
    """二階微分を含む元の縮約作用密度(4π/2κ を除く)。部分積分をしていない。"""
    s, al, be = p1/A, N1/(N*A), R1/(R*A)
    m0, m1, m2 = al*s, (p2 - p1*A1/A)/A**2, be*s
    NN, RR = (N2 - N1*A1/A)/(N*A*A), (R2 - R1*A1/A)/(R*A*A)
    X = -s*s/2
    G2, G3, G4, G4X, G5, G5X, F4, F5 = theory(X, a, k, **kw)
    e2 = m0*m1 + 2*m0*m2 + 2*m1*m2 + m2*m2
    e3 = m1*(2*m0*m2 + m2*m2) + m0*m2*m2
    ric = -2*(NN + 2*RR + 2*al*be + be**2 - 1/R**2)
    ein = (2*RR + be**2 - 1/R**2)*m0 + (2*al*be + be**2 - 1/R**2)*m1 + 2*(NN + RR + al*be)*m2
    return N*A*R*R*(G2 - G3*(m0 + m1 + 2*m2) + G4*ric + 2*G4X*e2 + G5*ein - G5X*e3
                    + 4*X*F4*(2*m0*m2 + m2*m2) + 12*X*F5*m0*m2*m2)


def bump(z, lib=np):
    """exp(1-1/(1-z²)) の値と z の1、2階微分。C^∞ のコンパクト台。"""
    q = 1 - z*z
    f = lib.exp(1 - 1/q)
    g1 = -2*z/q**2
    g2 = -2/q**2 - 8*z*z/q**3
    return f, f*g1, f*(g1*g1 + g2)


def test_fn(l, L, c, lib=np):
    """(c0 + c1 z + c2 z²)·bump, z=l/L。l 微分を返す。c1 は z の傾き。"""
    z = l/L
    b, b1, b2 = bump(z, lib)
    p, p1, p2 = c[0] + c[1]*z + c[2]*z*z, c[1] + 2*c[2]*z, 2*c[2]
    return p*b, (p1*b + p*b1)/L, (p2*b + 2*p1*b1 + p*b2)/L**2


_cache = {}


def bg_arrays(bg, ls):
    key = (str(bg.a), str(bg.lam), ls.tobytes())
    if key not in _cache:
        with mp.workdps(30):
            _cache[key] = np.array([[[float(c) for c in t] for t in bg.jet(mp.mpf(float(l)))] for l in ls])
    return _cache[key]


def Ls(bg, ls, v, s, L, **kw):
    """u+s v の L2。v は {'N':(c0,c1,c2),...}。s は実数または複素ステップ。"""
    J = bg_arrays(bg, ls)
    f = {q: [J[:, i, j] for j in range(3)] for i, q in enumerate(("N", "A", "R"))}
    p = [J[:, 3, 0], J[:, 3, 1]]
    for q, c in v.items():
        t = test_fn(ls, L, c)
        if q == "phi":
            p = [p[0] + s*t[1], p[1] + s*t[2]]
        else:
            f[q] = [x + s*y for x, y in zip(f[q], t)]
    N, A, R = f["N"], f["A"], f["R"]
    return L2(N[0], N[1], N[2], A[0], A[1], R[0], R[1], R[2], p[0], p[1], bg.fa, bg.fk, **kw)


def nodes(L, n, lo=0.0):
    x, w = np.polynomial.legendre.leggauss(n)
    return lo + (L - lo)*(x + 1)/2, (L - lo)*w/2


def dS(bg, v, s, L=1.0, n=120, **kw):
    """喉で左右に分けた積分。ΔS = S[u+s v]-S[u]。"""
    lp, w = nodes(L, n)
    ls, wl = np.concatenate([-lp[::-1], lp]), np.concatenate([w[::-1], w])
    return float(np.sum(wl*(Ls(bg, ls, v, s, L, **kw) - Ls(bg, ls, {}, 0, L, **kw))))


def formal(bg, v, L=1.0, n=120, cut=0.0, **kw):
    """I(v):被積分関数を先に微分して積分(複素ステップ)。"""
    lp, w = nodes(L, n, cut)
    ls, wl = np.concatenate([-lp[::-1], lp]), np.concatenate([w[::-1], w])
    return float(np.sum(wl*Ls(bg, ls, v, 1e-30j, L, **kw).imag)/1e-30)
