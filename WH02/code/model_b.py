"""モデル B: 平坦 5 次元時空に埋め込んだ円弧ブレーン。埋め込みから誘導計量・外曲率・接合応力を計算する。"""
import numpy as np
import sympy as sp
from common import D_GW_MPC, D_LY, GW_HI, YR, save, table
from scipy.integrate import quad
from scipy.optimize import brentq, minimize

MPC_LY = 3.261563777e6


def geometry():
    """座標 (t,s,z1,z2)、埋め込み (t,X,Y,z1,z2)。誘導計量、外曲率、Z2 接合の応力(1/(kappa5^2 R) 単位)。"""
    t, s, z1, z2 = sp.symbols("t s z1 z2", real=True)
    R = sp.Symbol("R", positive=True)
    co = [t, s, z1, z2]
    emb = sp.Matrix([t, R * sp.cos(s / R), R * sp.sin(s / R), z1, z2])
    eta = sp.diag(-1, 1, 1, 1, 1)
    J = emb.jacobian(co)
    h = sp.simplify(J.T * eta * J)
    nout = sp.Matrix([0, sp.cos(s / R), sp.sin(s / R), 0, 0])
    # 平坦な外部空間: K_ab = -n_A d_a d_b X^A
    K = sp.Matrix(4, 4, lambda a, b: sp.simplify(-(nout.T * eta * sp.diff(emb, co[a], co[b]))[0]))
    hinv = h.inv()
    Kout = hinv * K  # 法線が外向きのときの K^a_b
    # 円の内側を二枚残す Z2 接合。法線は - 側から + 側へ: - 側で外向き、+ 側で内向き
    jump = -Kout - Kout
    S = -(jump - sp.eye(4) * jump.trace())  # kappa5^2 S^a_b
    rho, ps, pz = -S[0, 0], S[1, 1], S[2, 2]
    return dict(h=h, K_ss=sp.simplify(Kout[1, 1]), rho=sp.simplify(rho), ps=sp.simplify(ps), pz=sp.simplify(pz), R=R)


def arc_length(theta, R):
    """埋め込み曲線の長さを数値積分で求める(R*theta を代入しない)。"""
    X = lambda s: np.array([R * np.cos(s / R), R * np.sin(s / R)])
    h = 1e-5 * R
    return quad(lambda s: np.linalg.norm((X(s + h) - X(s - h)) / (2 * h)), 0, theta * R)[0]


def shortest_bulk(theta, R, n=12):
    """端点を固定した折れ線の長さを最小化して外部空間の最短経路を求める(弦の公式を使わない)。"""
    A, B = np.array([R, 0.0]), np.array([R * np.cos(theta), R * np.sin(theta)])
    a = np.linspace(0, theta, n + 2)[1:-1]
    x0 = R * np.stack([np.cos(a), np.sin(a)], 1).ravel()
    def L(x):
        P = np.vstack([A, x.reshape(-1, 2), B])
        return np.linalg.norm(np.diff(P, axis=0), axis=1).sum()
    return minimize(L, x0, method="BFGS", options=dict(gtol=1e-10)).fun


def ratio(theta):
    return np.sinc(theta / 2 / np.pi)


def build_arrival(theta, u, D=D_LY, n=20001):
    """円弧が既に外部空間にあり、送出口・案内設備の設置先端が弧長 ut で進む場合の全所要時間。

    設置先端の点 s=ut に設備ができて初めてブレーン上へ戻せる。弦で追っても先端より先では戻れない。"""
    R = D / theta
    s = np.linspace(0, D, n)
    exit_time = np.maximum(s / u, 2 * R * np.sin(s / R / 2))  # 点 s で信号がブレーンに戻れる最早時刻
    return float(np.min(exit_time + (D - s)))  # 戻った後はブレーン上を光速で進む


def green_tail():
    """4 次元空間の遅延応答: 2 次元空間の解から Phi_4=-(1/2 pi r) d_r Phi_2 で作り、波動方程式を確認する。"""
    t, r = sp.symbols("t r", positive=True)
    g = (t**2 - r**2) ** sp.Rational(-3, 2)
    ok = sp.simplify(g.diff(t, 2) - g.diff(r, 2) - 3 / r * g.diff(r)) == 0
    # 滑らかな源 Q(t)=sin^4(pi t/T) (0<t<T) への応答
    T = .2
    Q = lambda x: np.where((x > 0) & (x < T), np.sin(np.pi * np.clip(x / T, 0, 1)) ** 4, 0)
    def phi2(r_, t_):
        if t_ <= r_:
            return 0.0
        um = np.arccosh(t_ / r_)
        ul = np.arccosh((t_ - T) / r_) if t_ - T > r_ else 0.0
        a, b = np.polynomial.legendre.leggauss(80)
        z = ul + (um - ul) * (a + 1) / 2
        return float(np.sum(b * Q(t_ - r_ * np.cosh(z))) * (um - ul) / 2 / (2 * np.pi))
    def phi4(r_, t_, h=1e-3):
        return -(phi2(r_ + h, t_) - phi2(r_ - h, t_)) / (2 * h) / (2 * np.pi * r_)
    ts = np.linspace(.9, 2.0, 221)
    f = np.array([phi4(1.0, x) for x in ts])
    pk = np.abs(f).max()
    table("B_tail", ["t c/r", "phi/peak"], [[a, b / pk] for a, b in zip(ts, f, strict=False)])
    return ok, float(np.abs(f[ts < 1 - 2e-3]).max() / pk), float(abs(f[-1]) / pk)


def main():
    g = geometry()
    th = sp.Symbol("theta", positive=True)
    ser = sp.series(2 * sp.sin(th / 2) / th, th, 0, 6).removeO()
    rows = []
    for a in (1e-3, .1, .5, 1.0, np.pi / 2, 2.0, 2.5, np.pi):
        R = D_LY / a
        L, B = arc_length(a, R), shortest_bulk(a, R)
        rows.append([a, R, L, B, L - B, B / L, ratio(a)])
    table("B_arc_chord", ["theta", "R_ly", "arc_yr", "bulk_yr", "gain_yr", "ratio_numeric", "ratio_formula"], rows)
    err = max(abs(r[5] - r[6]) for r in rows)
    R = D_LY / np.pi
    # GW170817: 重力波だけが外部空間を通り、一様曲率が経路全体に続く場合の theta の上限
    DG = D_GW_MPC * MPC_LY
    thg = brentq(lambda a: (1 / (1 - a * a / 24 + a**4 / 1920) - 1) - GW_HI, 1e-9, .1)
    Rmin = DG / thg
    th10 = D_LY / Rmin
    ok, pre, tail = green_tail()
    br = []
    for u in (.1, .5, .9, 1.0):
        T = build_arrival(np.pi, u)
        br.append([u, T, D_LY - T])
    table("B_build", ["u/c", "arrival_yr", "Delta_yr"], br)
    val = dict(h=str(g["h"].tolist()), K_ss=str(g["K_ss"]), rho=str(g["rho"]), ps=str(g["ps"]), pz=str(g["pz"]),
               series=str(ser), R_pi=R, t_pi=rows[-1][3], gain_pi=rows[-1][4], ratio_err=err, t_half=rows[4][3], gain_half=rows[4][4],
               gw_theta=thg, gw_Rmin_ly=Rmin, gw_gain_10ly_s=D_LY * th10**2 / 24 * YR, tail_pde_ok=bool(ok),
               pre_cone=pre, tail_t2=tail, build_best=max(r[2] for r in br))
    save("B", val)
    print(val)


if __name__ == "__main__":
    main()
