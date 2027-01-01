"""喉での P_q, Q_q の閉形式を記号計算で求め、derivations/throat_momenta.md に書く。

ゲージ l=r(P_q は l の取り替えで不変)。u=sqrt(h), psi=(u-1)/r=-sqrt2 y, w=sqrt(1-k y)、
A=1/(w u)、D=w u d/dr。w→0 の極限を取る。
"""
import json
import pathlib

import sympy as sp

import pathB as B
import theory as th

ROOT = pathlib.Path(__file__).resolve().parents[1]
r, lam, a = sp.symbols("r lambda alpha", positive=True)
u0, u1, u2, w, beta = sp.symbols("u u1 u2 w beta", positive=True)


def ddr(e):
    """r に関する全微分。u'=u1, u1'=u2, w'=-(k y)'/(2w)、k y = beta(1-u)/r"""
    ky = beta*(1 - u0)/r
    kyr = sp.diff(ky, r) + sp.diff(ky, u0)*u1
    return sp.diff(e, r) + sp.diff(e, u0)*u1 + sp.diff(e, u1)*u2 + sp.diff(e, w)*(-kyr/(2*w))


def fsub(kind):
    """理論関数と X 微分。y=(1-u)/(sqrt2 r), k=sqrt2 beta。
    G5 の対数 log((1-w)/(1+w)) は w^7 までの級数に置く(w→0 の極限には w^3 で足りる)。"""
    Y = th.y
    K = sp.sqrt(2)*beta
    if kind == "image":
        lg = -2*(w + w**3/3 + w**5/5 + w**7/7)
        G = dict(G2=8*a*Y**4*w, G3=-32*a/K**2*(w - w**3/3), G4=(1 - 4*a*Y**2)*w, G5=-8*a*lg,
                 F4=beta*(1 - 2*K*Y)*(4*a*Y**2 + 1)/(2*sp.sqrt(2)*Y**3*(3*K*Y - 2)*w**5),
                 F5=-sp.sqrt(2)*a*beta*(1 - 2*K*Y)/(3*Y**3*(3*K*Y - 2)*w**7))
        Xy = Y*(3*K*Y - 2)
    else:
        G = {q: v.subs(th.al, a) for q, v in th.seed_functions().items() if q != "X"}
        Xy = -2*Y
    ex = {}
    ysol = (1 - u0)/(sp.sqrt(2)*r)
    for q, e in G.items():
        for j in range(3):
            ex[sp.Symbol(f"{q}_{j}")] = e.subs(Y, ysol)
            e = (sp.diff(e, Y) + sp.diff(e, w)*(-K/(2*w)))/Xy
    return ex


def throat(kind, only=None):
    pa = B.partials()
    A = 1/((w if kind == "image" else 1)*u0)
    p1 = (u0 - 1)/(r*u0)
    bg = {B.N: u0, B.N1: u1, B.N2: u2, B.A: A, B.A1: ddr(A), B.R: r, B.R1: 1, B.R2: 0, B.p1: p1, B.p2: ddr(p1)}
    fs = fsub(kind)
    ev = lambda e: e.subs(fs).subs(bg, simultaneous=True)
    out = {}
    jobs = [("P_N", "N1", "N2"), ("P_R", "R1", "R2")] + ([("P_phi", "p1", "p2")] if kind == "image" else [])
    for n, f1, f2 in jobs:
        if only and n not in only:
            continue
        e = ev(pa[f1]) - ddr(ev(pa[f2]))
        # L は α について1次。長さの次元から r=1 とし、最後に α→α/r^2, u'→r u', P_N→r P_N で戻す。
        # u' の冪ごとに (u,w) だけの有理式へ分けて約分する。
        if kind == "image":
            e = e.subs(beta, (1 - w**2)*r/(1 - u0))      # k y = 1-w^2
        e = e.subs(r, 1)
        assert sp.diff(e, a, 2) == 0 or sp.simplify(sp.diff(e, a, 2).subs({u0: sp.Rational(3, 5), w: sp.Rational(1, 7), u1: 2, u2: 3})) == 0
        tot = 0
        for ia, ea in ((0, e.subs(a, 0)), (1, sp.diff(e, a).subs(a, 0))):
            assert sp.cancel(sp.diff(ea, u2).subs({u0: sp.Rational(3, 5), u1: 2})) == 0    # u'' は落ちる
            ea = ea.subs(u2, 0)
            for j in range(4):
                c = sp.cancel(sp.together((sp.diff(ea, u1, j) if j else ea).subs(u1, 0)/sp.factorial(j)))
                if kind == "image":
                    num, den = sp.fraction(c)
                    assert den.subs(w, 0) != 0            # w→0 で有限
                    c = sp.cancel(num.subs(w, 0)/den.subs(w, 0))
                assert j < 3 or c == 0
                tot += c*(a/r**2)**ia*(r*u1)**j
        e = tot*(r if n == "P_N" else 1)
        out[n] = sp.factor(sp.simplify(e))
    return out


def main():
    res = {}
    # 独立な部分を並列に
    from concurrent.futures import ProcessPoolExecutor
    with ProcessPoolExecutor(4) as ex:
        fu = [ex.submit(throat, kd, [q]) for kd, q in
              (("image", "P_N"), ("image", "P_R"), ("image", "P_phi"), ("seed", "P_N"), ("seed", "P_R"))]
        ou = [f.result() for f in fu]
    im, se = {**ou[0], **ou[1], **ou[2]}, {**ou[3], **ou[4]}
    # 種の場の方程式 h=1+r^2/(2α)(1-sqrt(1+8αM/r^3)) から u' を消去: S=sqrt(1+8αM/r^3)=1+2α(1-u^2)/r^2
    S = 1 + 2*a*(1 - u0**2)/r**2
    M = (S**2 - 1)*r**3/(8*a)
    # h' = r/α (1-S) + r^2/(2α) * 12 α M/(r^4 S)
    hp = sp.simplify(r/a*(1 - S) + 6*M/(r**2*S))
    u1s = sp.simplify(hp/(2*u0))
    for nm, d in (("image", im), ("seed_raw", se)):
        for q, e in d.items():
            f = sp.factor(sp.simplify(e.subs(u1, u1s).subs(u0, 1 - lam)))
            res[f"{nm}:{q}"] = dict(offshell=str(e), onshell=str(f), latex=sp.latex(f))
            print(nm, q, "|", e, "|", f)
    chk = {str(q): str(v) for q, v in th.printed_check().items()}
    (ROOT/"results/derive.json").write_text(json.dumps(dict(momenta=res, u1=str(u1s)), indent=1), encoding="utf8")
    return res, chk


if __name__ == "__main__":
    main()
