"""記号計算による証明部分。結果は results/derive.json。WH-03 の数値は使わない。"""
import json
import pathlib

import sympy as sp

import model as m
from model import al, k, y

OUT = pathlib.Path(__file__).resolve().parents[1]/"results"
v = sp.Symbol("r", positive=True)
res = {}
N, u, Y = (sp.Function(n, positive=True)(v) for n in ("N", "u", "Y"))
sg = sp.Symbol("sigma")                                       # φ' の符号。σ²=1

# 1. 場の方程式を使わない恒等式:同じ N,R=r,φ で、像の E_N と種の E_N が一致する
#    種 Abar=1/u、像 A=Abar/w。sbar=σ√2 Y。
W = sp.sqrt(1 - k*Y)
S2 = sp.sqrt(2)


def EN(th, A, s):
    e = m.euler(m.lagrangian(th, N, A, v, s, Y, v), N, v)
    return e


red = lambda e: sp.simplify(sp.expand(sp.powsimp(e)).subs(sg**3, sg).subs(sg**2, 1))
Es = red(EN(m.seed(), 1/u, sg*S2*Y))
Ei = EN(m.image(3), 1/(u*W), sg*S2*Y*W)
Ei5 = EN(m.image(5), 1/(u*W), sg*S2*Y*W)
q = sp.Symbol("q", positive=True)                              # q=w で有理化
Y1, Y2, u1, u2 = sp.symbols("Y1 Y2 u1 u2")


def rat(e):
    e = e.subs({sp.diff(Y, v, 2): Y2, sp.diff(Y, v): Y1, sp.diff(u, v, 2): u2, sp.diff(u, v): u1}).subs({Y: y, u: sp.Symbol("u0", positive=True)})
    e = e.subs(k, (1 - q**2)/y)
    e = sp.together(sp.powdenest(sp.simplify(e), force=True))
    n, d = sp.fraction(e)
    n = sp.expand(n)
    n = sum(c*sg**(p % 2) for (p,), c in sp.Poly(n, sg).terms())
    return sp.factor(sp.expand(n)/d)


res["E_N_seed_offshell"] = str(rat(Es))
res["offshell_identity_EN_image_minus_seed"] = str(sp.simplify(rat(Ei - Es)))
dF5 = rat(Ei5 - Ei)
res["printed_F5_extra"] = str(dF5)

# 2. 種の解を代入。u と S で有理化する(平方操作はしない。S>0, u>0 を記号で残す)
U, S = sp.symbols("u S", positive=True)
a_of = (S - 1)*v**2/(2*(1 - U**2))                             # 1-u²=r²(S-1)/2α
up = (1 - U**2)*(3 - S)/(4*U*S*v)                               # h の閉形式の微分
h = 1 + v**2/(2*al)*(1 - sp.sqrt(1 + 8*al*sp.Symbol("M", positive=True)/v**3))
Mx = sp.Symbol("M", positive=True)
chk = sp.diff(h, v)*v - (1 - h)*(3 - sp.sqrt(1 + 8*al*Mx/v**3))/(2*sp.sqrt(1 + 8*al*Mx/v**3))
res["check_r_h_r"] = str(sp.simplify(chk))
u0 = sp.Symbol("u0", positive=True)
Yb = (1 - U)/(S2*v)
sol = {u1: up, Y1: (-up*v - (1 - U))/(S2*v**2)}
on = lambda sign: sp.factor(sp.simplify(rat(Es).subs(sg, sign).subs(sol).subs({y: Yb, u0: U}).subs(al, a_of)))
right, left = on(-1), on(1)
res["right_onshell"] = str(right)
target = 16*al*U*(1 - U)**2*(3*(1 + U) - (1 - U)*S)/(v**2*S)*(1/U)   # Abar=1/u を含む(座標 r)
res["left_onshell_minus_closed_form"] = str(sp.simplify(left - target.subs(al, a_of)))
res["left_onshell"] = str(left)

# 3. φ の方程式:J=∂L/∂s の因数分解(種、N=u)
a, b, s = sp.symbols("a b s")
Ls = 2*al*s**4 - 4*al*s**2/v**2 - sp.Rational(8, 3)*al*s**3*(a + 2*b) + 2*al*s**2*(4*a*b + 2*b**2) - 8*al*s*a*b**2 + 8*al*s*a/v**2
Jc = sp.factor(sp.diff(Ls, s))
res["current"] = str(sp.simplify(Jc - 8*al*(a - s)*(1/v**2 - (s - b)**2)))
Jl = Jc.subs({s: (1 - U)/v, a: up, b: U/v})
res["current_left"] = str(sp.factor(sp.simplify(Jl)))
res["other_root_current"] = str(sp.simplify(Jc.subs({s: (U + 1)/v, b: U/v})))

# 4. F5 の冪:縮退条件
th = m.image(3)
dX = lambda f: sp.diff(f, y)/sp.diff(th["X"], y)
F5 = th["X"]*dX(th["G5"])*th["F4"]/(3*(th["G4"] - 2*th["X"]*dX(th["G4"])))
res["F5_degeneracy_over_y3"] = str(sp.simplify(F5/m.image(3)["F5"]))
res["F5_degeneracy_over_printed"] = str(sp.simplify(F5/m.image(5)["F5"]))

# 5. 喉の展開と、原著 (B.4)
lam, r0 = sp.symbols("lambda r0", positive=True)
S0 = 1 + 2*al*lam*(2 - lam)/r0**2
ru = up.subs({U: 1 - lam, S: S0, v: r0})
F0 = (1 - lam)**2*(lam + r0*ru)/(2*lam)
B4 = (1 - lam)*(al*lam*(3*lam**2 - 8*lam + 4) + (4 - 3*lam)*r0**2)/(4*(r0**2 - 2*al*(lam - 2)*lam))
res["F0"] = str(sp.factor(F0))
res["F0_minus_B4"] = str(sp.simplify(F0 - B4))
t = sp.Symbol("t")
g = F0.subs(al, t*r0**2/(lam*(2 - lam)))/(1 - lam)
res["F0_over_1ml_t0_t1"] = [str(sp.factor(g.subs(t, i))) for i in (0, 1)]
res["F0_over_1ml_dt"] = str(sp.factor(sp.diff(g, t)))
(OUT/"derive.json").write_text(json.dumps(res, indent=1, ensure_ascii=False), encoding="utf8")
for a_, b_ in res.items():
    print(a_, "=", b_)
