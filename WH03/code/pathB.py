"""経路B:静的球対称の縮約ラグランジアンを共変作用から組み、P_q, Q_q, E_q を求める。

ds^2=-N^2dt^2+A^2dl^2+R^2dΩ^2。角度積分の 4π と 1/(2κ) は外に出す。
"""
import functools

import mpmath as mp
import sympy as sp

import theory as th

N, N1, N2, A, A1, R, R1, R2, p1, p2 = V = sp.symbols("N N1 N2 A A1 R R1 R2 p1 p2")
FN = ["G2", "G3", "G4", "G5", "F4", "F5"]


def reduced_lagrangian():
    """理論関数を X の未定関数として残した L/(4π) (√-g sinθ を除いた N A R^2 込み)。"""
    a, b, s = N1/(N*A), R1/(R*A), p1/A
    D = lambda f1, f, : None  # noqa
    Ds = (p2 - p1*A1/A)/A**2
    Na = (N2 - N1*A1/A)/(N*A**2)            # N の二階共変微分 /N = Da+a^2
    Rb = (R2 - R1*A1/A)/(R*A**2)            # Db+b^2
    X = -s**2/2
    Xs = sp.Symbol("Xs")
    G = {f: sp.Function(f)(Xs) for f in FN}
    dX = lambda f: sp.diff(G[f], Xs)
    ev = [a*s, Ds, b*s, b*s]
    t = ev[0], ev[2], ev[3]
    e1 = sum(ev)
    e2 = sum(ev[i]*ev[j] for i in range(4) for j in range(i))
    e3 = sum(ev[i]*ev[j]*ev[m] for i in range(4) for j in range(i) for m in range(j))
    t2 = t[0]*t[1] + t[0]*t[2] + t[1]*t[2]
    t3 = t[0]*t[1]*t[2]
    Ric = -2*(Na + 2*Rb + 2*a*b + b**2 - 1/R**2)
    Gt = 2*Rb + b**2 - 1/R**2
    Gl = 2*a*b + b**2 - 1/R**2
    Gth = Na + Rb + a*b
    L = G["G2"] - G["G3"]*e1 + G["G4"]*Ric + dX("G4")*2*e2 \
        + G["G5"]*(Gt*ev[0] + Gl*ev[1] + 2*Gth*ev[2]) - dX("G5")*e3 \
        + 4*Xs*G["F4"]*t2 + 12*Xs*G["F5"]*t3
    return N*A*R**2*L, X, Xs


@functools.lru_cache
def partials():
    """∂L/∂(各変数)。理論関数は fn_j = d^j f/dX^j の記号に置く。"""
    L, X, Xs = reduced_lagrangian()
    dXd = {v: sp.diff(X, v) for v in V}
    subs = {}
    for f in FN:
        for j in (3, 2, 1, 0):
            fx = sp.Function(f)(Xs)
            subs[sp.diff(fx, Xs, j) if j else fx] = sp.Symbol(f"{f}_{j}")
    out = {}
    for v in V:
        e = sp.diff(L, v) + sp.diff(L, Xs)*dXd[v]
        for a_, b_ in subs.items():
            e = e.subs(a_, b_)
        out[v.name] = e.subs(Xs, X)
    e = L
    for a_, b_ in subs.items():
        e = e.subs(a_, b_)
    out["L"] = e.subs(Xs, X)
    return out


FS = [sp.Symbol(f"{f}_{j}") for f in FN for j in range(3)]


@functools.lru_cache
def compiled():
    pa = partials()
    keys = list(pa)
    return keys, sp.lambdify(list(V) + FS, [pa[q] for q in keys], "mpmath", cse=True)


@functools.lru_cache
def func_table(kind, f5="derived"):
    """理論関数とその X 微分 (j=0,1,2) を y の関数として。w は独立引数に残し、枝の符号を明示する。"""
    fs = th.image_functions(f5) if kind == "image" else th.seed_functions()
    Xy = fs["X"]
    out = []
    for f in FN:
        e = fs[f]
        for j in range(3):
            out.append(e)
            e = sp.diff(e, th.y)/sp.diff(Xy, th.y)
    return sp.lambdify((th.y, th.al, th.b1), out, "mpmath", cse=True)


class Background:
    """像の解(kind='image')または種。r^2=r0^2+l^2。
    scalar: 'even' は φ(-l)=φ(l)、'odd' は φ(-l)=-φ(l)。branch: 左側の sqrt(W^-1) の符号。"""

    def __init__(self, a, lam, f5="derived", scalar="even", branch=1, kind="image", perturb=None):
        self.a, self.lam = mp.mpf(a), mp.mpf(lam)
        a_, l_ = self.a, self.lam
        self.r0 = (1 + mp.sqrt(1 - a_*l_**3*(2 - l_)**3))/(l_*(2 - l_))
        self.b1 = self.r0/l_
        self.f5, self.scalar, self.branch, self.kind = f5, scalar, branch, kind
        self.perturb = perturb or {}
        self.tab = func_table(kind, f5)

    def h(self, r):
        return 1 + r*r/(2*self.a)*(1 - mp.sqrt(1 + 8*self.a/r**3))

    def psi(self, r):                       # sqrt(h) φ_r (<0)
        return (mp.sqrt(self.h(r)) - 1)/r

    def Wi(self, r):
        return 1 + self.b1*self.psi(r)

    def fields(self, l):
        """l>0 での N,A,R,φ' の値(l はテイラー展開可能な引数)。"""
        r = mp.sqrt(self.r0**2 + l*l)
        h = self.h(r)
        A = l/r/mp.sqrt(h*(self.Wi(r) if self.kind == "image" else 1))
        return mp.sqrt(h), A, r, self.psi(r)/mp.sqrt(h)*l/r

    def taylor(self, l, n):
        """l≠0 での各場の l 微分。左側は偶奇性から構成する。"""
        L = abs(l)
        T = [mp.taylor(lambda u, i=i: self.fields(u)[i], L, n) for i in range(4)]
        T = [[c*mp.factorial(j) for j, c in enumerate(t)] for t in T]
        if l < 0:
            for i in range(3):
                T[i] = [c*(-1)**j for j, c in enumerate(T[i])]
            sg = 1 if self.scalar == "even" else -1
            T[3] = [c*sg*(-1)**(j + 1) for j, c in enumerate(T[3])]
        return T

    def parts(self, l):
        """点 l での ∂L/∂v の辞書。"""
        T = self.taylor(l, 2)
        vals = [T[0][0], T[0][1], T[0][2], T[1][0], T[1][1], T[2][0], T[2][1], T[2][2], T[3][0], T[3][1]]
        r = mp.sqrt(self.r0**2 + l*l)
        f = list(self.tab(-self.psi(r)/mp.sqrt(2), self.a, self.b1))
        if self.kind == "image" and l < 0 and self.branch < 0:
            f = [-c for c in f]             # 全ての理論関数は w について奇 → 枝の反転は全体の符号
        for name, eps in self.perturb.items():
            i = FN.index(name)*3
            for j in range(3):
                f[i + j] *= 1 + mp.mpf(eps)
        keys, fun = compiled()
        return dict(zip(keys, fun(*vals, *f)))


def momenta(bg, l, dl=None):
    """P_q, Q_q, E_q (点 l)。微分は中心差分の高次多倍長(mp.diff)で行う。"""
    memo = {}

    def g(name):
        def f(u):
            if u not in memo:
                memo[u] = bg.parts(u)
            return memo[u][name]
        return f
    h = dl or mp.mpf(10)**(-mp.mp.dps//5)*min(1, abs(l))
    # 8次精度の差分
    c1 = [mp.mpf(x) for x in ("0.8", "-0.2")] + [mp.mpf(4)/105, -mp.mpf(1)/280]
    c2 = [mp.mpf(8)/5, -mp.mpf(1)/5, mp.mpf(8)/315, -mp.mpf(1)/560]
    d1 = lambda f: sum(c*(f(l + (i+1)*h) - f(l - (i+1)*h)) for i, c in enumerate(c1))/h
    d2 = lambda f: (sum(c*(f(l + (i+1)*h) + f(l - (i+1)*h)) for i, c in enumerate(c2)) - mp.mpf(205)/72*f(l))/h**2
    z = bg.parts(l)
    out = {}
    out["Q_N"], out["Q_R"], out["Q_phi"], out["Q_A"] = z["N2"], z["R2"], z["p2"], mp.mpf(0)
    out["P_N"] = z["N1"] - d1(g("N2"))
    out["P_R"] = z["R1"] - d1(g("R2"))
    out["P_phi"] = z["p1"] - d1(g("p2"))
    out["P_A"] = z["A1"]
    out["E_N"] = z["N"] - d1(g("N1")) + d2(g("N2"))
    out["E_R"] = z["R"] - d1(g("R1")) + d2(g("R2"))
    out["E_A"] = z["A"] - d1(g("A1"))
    out["E_phi"] = -d1(g("p1")) + d2(g("p2"))
    # 規格化:各方程式の項の大きさ
    out["scale_N"] = abs(z["N"]) + abs(d1(g("N1"))) + abs(d2(g("N2")))
    out["scale_R"] = abs(z["R"]) + abs(d1(g("R1"))) + abs(d2(g("R2")))
    out["scale_A"] = abs(z["A"]) + abs(d1(g("A1")))
    out["scale_phi"] = abs(d1(g("p1"))) + abs(d2(g("p2")))
    out["parts"] = z
    return out
