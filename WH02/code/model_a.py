"""モデル A: P(X)=X-alpha X^2/Lambda^4。作用から二次作用・特性面・応力を導き、数値に戻す。

y = alpha X/Lambda^4。y>0 は時間的勾配の背景、y<0 は空間的勾配の背景(A')。
"""
import itertools

import numpy as np
import sympy as sp
from common import D_LY, EV, GW_LO, HBAR, LY, YR, C, G, save, table
from scipy.integrate import quad
from scipy.optimize import brentq

X, al, L4, q, p, eps = sp.symbols("X alpha Lambda4 q p epsilon", positive=True)
y = sp.Symbol("y", real=True)


def P_of(X_):
    return X_ - al * X_**2 / L4


def quadratic_action(background):
    """phi = 背景 + eps*pi を L=P(X) に代入し、eps^2 の係数(pi の一階微分の二次形式)を返す。"""
    pt, px, py, pz = sp.symbols("pi_t pi_x pi_y pi_z", real=True)
    bt, bx = {"time": (q, 0), "space": (0, p)}[background]
    Xf = ((bt + eps * pt) ** 2 - (bx + eps * px) ** 2 - (eps * py) ** 2 - (eps * pz) ** 2) / 2
    ser = sp.expand(P_of(Xf))
    Lag2, Lag3 = sp.expand(ser.coeff(eps, 2)), sp.expand(ser.coeff(eps, 3))
    sub = {"time": {q: sp.sqrt(2 * y * L4 / al)}, "space": {p: sp.sqrt(-2 * y * L4 / al)}}[background]
    co = {n: sp.factor(sp.simplify(2 * Lag2.coeff(v, 2).subs(sub))) for n, v in
          dict(tt=pt, xx=px, yy=py).items()}
    return co, sp.factor(Lag3), (pt, px, py)


def eom_symbol():
    """d_mu(P_X d^mu phi)=0 の主部。一般の勾配 (a,b) の上の対称行列 A^{mu nu} d_mu d_nu phi を返す。"""
    t, x = sp.symbols("t x")
    f = sp.Function("phi")(t, x)
    Xf = (f.diff(t) ** 2 - f.diff(x) ** 2) / 2
    PX = 1 - 2 * al * Xf / L4
    e = sp.expand((PX * f.diff(t)).diff(t) - (PX * f.diff(x)).diff(x))
    a, b = sp.symbols("a b", real=True)
    s2 = sp.symbols("f_tt f_tx f_xx")
    e = e.subs({f.diff(t, 2): s2[0], f.diff(t, x): s2[1], f.diff(x, 2): s2[2]}).subs({f.diff(t): a, f.diff(x): b})
    e = sp.expand(e)
    return [sp.factor(e.coeff(s)) for s in s2], (a, b)


def stress():
    """T_mu nu = P_X d_mu phi d_nu phi + g_mu nu P から、背景静止系の密度・圧力。"""
    PX = sp.diff(P_of(X), X)
    e_t = 2 * X * PX - P_of(X)
    sub = {X: y * L4 / al}
    out = {k: sp.factor(sp.simplify(v.subs(sub) * al / L4)) for k, v in
           dict(rho=e_t, p=P_of(X), nec=2 * X * PX).items()}
    return out  # 単位 Lambda^4/alpha


def forward_amplitude():
    """c2 X^2 の接触相互作用から 2->2 の樹木振幅を外線の全置換で計算(全運動量を内向き)。"""
    c2, s, t = sp.symbols("c2 s t")
    u = -s - t
    dot = {(0, 1): -s / 2, (2, 3): -s / 2, (0, 2): -t / 2, (1, 3): -t / 2, (0, 3): -u / 2, (1, 2): -u / 2}
    d = lambda i, j: dot[tuple(sorted((i, j)))]
    A = sum(d(a, b) * d(c, e) for a, b, c, e in itertools.permutations(range(4))) * c2 / 4
    return sp.factor(A), sp.factor(A.subs(t, 0)), c2


def uv_example():
    """U(1) 模型 -|dPhi|^2 - (lam/4)(rho^2-v^2)^2 を化学ポテンシャル q の背景で線形化する。

    重い動径場を消去した P(X) と、消去しない場合の全分散関係を返す。"""
    rho, v, lam, w, k, X_ = sp.symbols("rho v lambda omega k X", positive=True)
    L = rho**2 * X_ - lam * (rho**2 - v**2) ** 2 / 4
    r2 = v**2 + 2 * X_ / lam
    assert sp.simplify(sp.diff(L, rho).subs(rho, sp.sqrt(r2))) == 0
    PX = sp.expand(sp.simplify(L.subs(rho, sp.sqrt(r2))))
    # 線形化: drho と rho0*dtheta。混合項 2 q drho * d_t(rho0 dtheta)
    M2 = 2 * lam * r2.subs(X_, q**2 / 2)
    disp = sp.expand((w**2 - k**2 - M2) * (w**2 - k**2) - 4 * q**2 * w**2)
    return PX, disp, (w, k, v, lam), M2


def charge_profile(s):
    """静的点電荷の無次元勾配 e=sqrt|y|: e(1+2e^2)=1/s^2。s=r/r_V。"""
    return brentq(lambda e: e * (1 + 2 * e * e) - 1 / s**2, 0, 1 / s**2 + 1)


def main():
    co, L3, _ = quadratic_action("time")
    cs, L3s, _ = quadratic_action("space")
    K, Gc = co["tt"], sp.factor(-co["xx"])
    assert sp.simplify(K - (1 - 6 * y)) == 0 and sp.simplify(Gc - (1 - 2 * y)) == 0
    st = stress()
    c2f = sp.lambdify(y, Gc / K)
    cpar = sp.lambdify(y, sp.simplify(-cs["xx"] / cs["tt"]))
    amp, amp0, c2 = forward_amplitude()
    val = dict(K=str(K), G=str(Gc), space_tt=str(cs["tt"]), space_xx=str(sp.factor(-cs["xx"])),
               space_yy=str(sp.factor(-cs["yy"])), rho=str(st["rho"]), pressure=str(st["p"]), nec=str(st["nec"]),
               amplitude=str(amp), amplitude_forward=str(amp0), cubic=str(L3))

    # 速度表。無効領域は速度を出さず、理由を書く
    rows = []
    for v in [-1.0, -0.1, -0.05, 0, 0.01, 0.05, 0.10, 1 / 6 - 1e-3, 1 / 6 + 1e-3, 0.3, 0.5 - 1e-3, 0.5 + 1e-3]:
        k, g = 1 - 6 * v, 1 - 2 * v
        if v < 0:
            s = cpar(v) ** 0.5
            rows.append([v, k, g, s, D_LY / s, D_LY - D_LY / s, "有効(空間的勾配、勾配方向の速度)"])
        elif k > 0 and g > 0:
            s = c2f(v) ** 0.5
            rows.append([v, k, g, s, D_LY / s, D_LY - D_LY / s, "有効"])
        else:
            rows.append([v, k, g, "", "", "", "無効: 勾配不安定(K<0<G)" if g > 0 else "無効: ゴースト(K<0,G<0)"])
    table("A_speed", ["y", "K", "G", "c_s/c", "t_10ly_yr", "gain_yr", "判定"], rows)
    y0 = 0.05
    s0 = c2f(y0) ** 0.5
    val |= dict(cs_005=s0, t_005=D_LY / s0, gain_005=D_LY - D_LY / s0, tprep_max_005=D_LY * (1 - 1 / s0),
                cs_001=c2f(0.01) ** .5, t_001=D_LY / c2f(.01) ** .5, cs_010=c2f(.1) ** .5, t_010=D_LY / c2f(.1) ** .5,
                boost_ctc=1 / s0, cpar_m005=cpar(-.05) ** .5, t_m005=D_LY / cpar(-.05) ** .5, cpar_inf=3 ** .5,
                t_cpar_inf=D_LY / 3**.5)

    # 強結合尺度: x=c_s x~ と正準規格化で三次結合を測る。Lambda3^2/Lambda^2 = K^{3/4}G^{3/4}/sqrt(2 y)(alpha=1)
    lam3 = lambda v: ((1 - 6 * v) * (1 - 2 * v)) ** 0.375 / (2 * v) ** 0.25
    table("A_strong_coupling", ["y", "c_s/c", "Lambda3/Lambda(alpha=1)"],
          [[v, c2f(v) ** .5, lam3(v)] for v in (.01, .05, .1, .15, .16, .1666, .16666)])
    val |= dict(lam3_005=lam3(.05), lam3_near=lam3(.16666), cs_near=c2f(.16666) ** .5)

    # 逆重力: 半径 5 ly の球で 2GM/(Rc^2)<=0.1 を課した密度上限と、そこから出る Lambda
    R = D_LY / 2 * LY
    rho_max = 0.1 * 3 * C**4 / (8 * np.pi * G * R**2)
    rho_hat = float(st["rho"].subs(y, y0))
    unit = rho_max / rho_hat  # Lambda^4/alpha [J/m^3]
    ev4 = EV**4 / (HBAR * C) ** 3
    Lam = (unit / ev4) ** .25
    t_H = C / np.sqrt(8 * np.pi * G * rho_max / 3) / YR
    val |= dict(rho_max=rho_max, rho_max_mass=rho_max / C**2, rho_hat=rho_hat, w_005=float((st["p"] / st["rho"]).subs(y, y0)),
                unit_max=unit, Lambda_eV=Lam, cutoff_nm=HBAR * C / (Lam * EV) * 1e9, hubble_yr=t_H)
    # 壁で維持する台: 外側はヌル波 phi=q(t-n)。必要な仕事率 q^2=2X を外向きに流す
    flux_ratio = 2 / (1 - 3 * y0)  # 壁一枚当たりの流束 / (rho c)
    val |= dict(flux_over_rho_c=flux_ratio, wall_power=flux_ratio * rho_max * C,
                refresh_s_100m=100 * (1 - 3 * y0) / (4 * C))
    # 膨張による希釈: a^3 P_X phidot = 一定
    chg = lambda v: (1 - 2 * v) * np.sqrt(v)
    y2 = brentq(lambda v: chg(v) - chg(y0) / 8, 0, y0)
    val |= dict(y_after_double=y2, cs_after_double=c2f(y2) ** .5)

    # A': 点電荷の周りの静的場。利得と自己エネルギーは r_V で決まる
    f = lambda s: 1 - np.sqrt((1 + 2 * charge_profile(s) ** 2) / (1 + 6 * charge_profile(s) ** 2))
    gain = sum(quad(f, a, b, limit=200)[0] for a, b in ((1e-4, .1), (.1, 1), (1, 10), (10, 1e3)))
    e = lambda s: s**2 * charge_profile(s) ** 2 * (1 + charge_profile(s) ** 2)
    J = 4 * np.pi * sum(quad(e, a, b, limit=200)[0] for a, b in ((1e-4, .1), (.1, 1), (1, 10), (10, 1e3)))
    rV = LY
    unit_p = 0.1 * C**4 * rV / (2 * G * J * rV**3)
    val |= dict(charge_gain=gain, charge_energy=J, charge_unit_max=unit_p, charge_mass_1ly=J * rV**3 * unit_p / C**2,
                charge_y_at_rV=charge_profile(1.0) ** 2,
                charge_mass_msun=J * rV**3 * unit_p / C**2 / 1.98847e30)
    table("A_static_charge", ["r/r_V", "|y|", "c_radial/c"],
          [[s, charge_profile(s) ** 2, np.sqrt((1 + 6 * charge_profile(s) ** 2) / (1 + 2 * charge_profile(s) ** 2))]
           for s in (.03, .1, .3, .5, 1, 2, 3, 5, 10)])

    # A'': 物質が g+B dphi dphi に結合する場合。GW170817 の範囲を 10 光年の一様背景に当てる
    val["disformal_gain_us"] = D_LY * YR * abs(GW_LO) * 1e6

    # 紫外完成の例の分散関係: 低波数の音速は c 未満、高波数の群速度は c
    PX, disp, (w, k, v, lam), M2 = uv_example()
    num = {v: 1, lam: 1, q: sp.Rational(1, 2)}
    dn = disp.subs(num)
    ks = np.logspace(-2, 3, 26)
    rw = []
    for kk in ks:
        c = sp.Poly(dn.subs(k, kk), w).all_coeffs()
        w2 = min(np.roots([float(c[0]), float(c[2]), float(c[4])]).real)
        F = sp.lambdify((w, k), dn)
        W = np.sqrt(w2)
        h = 1e-6
        vg = -((F(W, kk * (1 + h)) - F(W, kk * (1 - h))) / (2 * kk * h)) / ((F(W * (1 + h), kk) - F(W * (1 - h), kk)) / (2 * W * h))
        rw.append([kk, W / kk, vg])
    table("A_uv_dispersion", ["k", "phase_velocity", "group_velocity"], rw)
    m2 = float(M2.subs(num))
    val |= dict(uv_P=str(PX), uv_cs=float(np.sqrt(m2 / (m2 + 4 * .25))), uv_vph_low=rw[0][1], uv_vph_high=rw[-1][1], uv_vg_max=max(r[2] for r in rw))
    save("A", val)
    print({k: val[k] for k in ("K", "G", "space_xx", "rho", "t_005", "amplitude_forward", "uv_P", "uv_cs", "Lambda_eV", "charge_gain", "charge_energy", "charge_mass_msun", "hubble_yr")})


if __name__ == "__main__":
    main()
