"""モデル A の 1+1 次元非線形発展。保存則 u_t=v_x, (P_X v)_t=(P_X u)_x (u=phi_x, v=phi_t)を有限体積法で解く。

単位は alpha/Lambda^4=1、c=1。y=(v^2-u^2)/2。
使い方: python sim_a.py [front|collide|slab|pulse|cylinder] (引数なしは全部)
"""
import sys
from concurrent.futures import ProcessPoolExecutor

import numpy as np
from common import save, table


def recover_v(rho, u, v):
    """rho=(1-(v^2-u^2))v を v について解く。K>0 の枝をニュートン法で追う。"""
    for _ in range(30):
        f = (1 + u * u - v * v) * v - rho
        d = 1 + u * u - 3 * v * v
        dv = f / d
        v = v - dv
        if np.max(np.abs(dv)) < 1e-14:
            break
    if np.any(1 + u * u - 3 * v * v <= 0):
        raise FloatingPointError("K<=0 に達した")
    return v


def char_speeds(u, v):
    """主部 A f_tt + 2B f_tx + C f_xx=0 の特性速度。"""
    y = (v * v - u * u) / 2
    PX = 1 - 2 * y
    A, B, Cc = PX - 2 * v * v, 2 * u * v, -PX - 2 * u * u  # P_XX=-2
    r = np.sqrt(np.maximum(B * B - A * Cc, 0))
    return (B - r) / A, (B + r) / A


def rhs(U, v, dx):
    def mm(a, b):
        return np.where(a * b > 0, np.where(abs(a) < abs(b), a, b), 0)
    u = U[0]
    W = np.array([u, v])
    dW = np.zeros_like(W)
    dW[:, 1:-1] = mm(W[:, 1:-1] - W[:, :-2], W[:, 2:] - W[:, 1:-1])
    Lf, Rt = (W + dW / 2)[:, :-1], (W - dW / 2)[:, 1:]
    f = lambda w: np.array([-w[1], -(1 + w[0] ** 2 - w[1] ** 2) * w[0]])
    cons = lambda w: np.array([w[0], (1 + w[0] ** 2 - w[1] ** 2) * w[1]])
    s = np.maximum.reduce([np.abs(c) for w in (Lf, Rt) for c in char_speeds(*w)])
    F = (f(Lf) + f(Rt)) / 2 - s * (cons(Rt) - cons(Lf)) / 2
    out = np.zeros_like(U)
    out[:, 1:-1] = -(F[:, 1:] - F[:, :-1]) / dx
    return out


def evolve(x, u, v, T, times=(), drive=None, cfl=0.4):
    dx = x[1] - x[0]
    U = np.array([u, (1 + u * u - v * v) * v])
    t, snaps, times = 0.0, [], list(times)
    while t < T - 1e-12:
        s = max(np.max(np.abs(c)) for c in char_speeds(U[0], v))
        dt = min(cfl * dx / s, T - t, *(q - t for q in times[:1]))
        def bc(U, v, tt):
            if drive:
                U[0][:2], v[:2] = drive(tt)
                U[1][:2] = (1 + U[0][:2] ** 2 - v[:2] ** 2) * v[:2]
            return U, v
        U1 = U + dt * rhs(U, v, dx)
        v1 = recover_v(U1[1], U1[0], v)
        U1, v1 = bc(U1, v1, t + dt)
        U2 = (U + U1 + dt * rhs(U1, v1, dx)) / 2
        v = recover_v(U2[1], U2[0], v1)
        U, v = bc(U2, v, t + dt)
        t += dt
        if times and abs(t - times[0]) < 1e-12:
            snaps.append((t, U[0].copy(), v.copy()))
            times.pop(0)
    return U[0], v, snaps


def front():
    """真空へ片側から場を送り込む。先端速度と、先端の後ろの X を測る。"""
    n, L = 2000, 1.0
    x = (np.arange(n) + .5) * L / n
    q = 0.4
    ramp = lambda t: q * min(1, t / .02)
    _, _, s = evolve(x, np.zeros(n), np.zeros(n), .8, (.4, .8), drive=lambda t: (-ramp(t), ramp(t)))
    pos = [x[np.where(v > q / 2)[0].max()] for _, _, v in s]
    y = np.abs(s[-1][2] ** 2 - s[-1][1] ** 2).max() / 2
    return dict(front_speed=(pos[1] - pos[0]) / .4, front_max_abs_y=float(y))


def collide():
    """両端から来るヌル波(振幅 a)の衝突。重なり領域の y と境界速度を解析解 s=1/(1-2y) と比べる。"""
    n = 4000
    x = (np.arange(n) + .5) / n - .5
    a = 0.17
    u = np.where(x < 0, -a, a)  # 左から右行波、右から左行波
    v = np.full(n, a)
    _, _, s = evolve(x, u, v, .3, (.15, .3))
    yy = [(v * v - u * u) / 2 for _, u, v in s]
    ym = float(np.median(yy[1][abs(x) < .1]))
    pos = [x[np.where(Y > ym / 2)[0].max()] for Y in yy]
    sp = (pos[1] - pos[0]) / .15
    return dict(collide_y=ym, collide_front=sp, collide_front_exact=1 / (1 - 2 * ym),
                collide_cs=np.sqrt((1 - 2 * ym) / (1 - 6 * ym)))


def slab():
    """源で支えない有限の台(幅1、y=0.05)。中心で背景が崩れ始める時刻と崩壊後の y を測る。"""
    n = 4000
    x = (np.arange(n) + .5) * 3 / n - 1.5
    q = np.sqrt(.1)
    v = np.where(abs(x) < .5, q, 0.0)
    ts = np.arange(.3, 1.0, .02)
    _, _, s = evolve(x, np.zeros(n), v, .98, ts[ts < .98])
    mid = [(t, float(np.interp(0, x, (v * v - u * u) / 2))) for t, u, v in s]
    tc = next(t for t, Y in mid if Y < .025)
    table("A_slab_center", ["t/(L/c)", "y_center"], mid)
    return dict(slab_collapse=tc, slab_cs_estimate=.5 / np.sqrt(9 / 7), slab_y_after=mid[-1][1])


def pulse():
    """一様背景 y=0.05 に置いた小さい擾乱のパルス速度(線形理論 sqrt(9/7) と独立に測る)。"""
    out = []
    for y0 in (0.0, .01, .05, .1):
        n = 1600
        x = (np.arange(n) + .5) / n
        q = np.sqrt(2 * y0)
        b = 1e-5 * np.exp(-((x - .15) / .02) ** 2)
        c = np.sqrt((1 - 2 * y0) / (1 - 6 * y0))
        _, _, s = evolve(x, -b / c, q + b, .5, (.1, .5))
        pk = []
        for _, _u, v in s:
            w = np.maximum((v - q), 0) ** 2
            pk.append(np.sum(w * x) / np.sum(w))
        out.append([y0, (pk[1] - pk[0]) / .4, c])
    table("A_pulse_speed", ["y", "measured", "sqrt(G/K)"], out)
    return dict(pulse_005=out[2][1], pulse_err=max(abs(a / b - 1) for _, a, b in out))


def cylinder():
    """細い円柱の表面を phi=q t に保つ(線形の外部場)。表面の動径勾配 |phi_r|/q の成長を測る。"""
    a, dr = 1.0, .05
    r = np.arange(a, 420, dr)
    dt = .5 * dr
    f0, f1 = np.zeros_like(r), np.zeros_like(r)
    f1[0] = dt
    rp, rm = (r[1:-1] + dr / 2) / r[1:-1], (r[1:-1] - dr / 2) / r[1:-1]
    rows, t = [], dt
    while t < 400:
        f2 = np.zeros_like(r)
        f2[1:-1] = 2 * f1[1:-1] - f0[1:-1] + (dt / dr) ** 2 * (rp * (f1[2:] - f1[1:-1]) - rm * (f1[1:-1] - f1[:-2]))
        t += dt
        f2[0] = t
        f0, f1 = f1, f2
        for T in (1, 3, 10, 30, 100, 300, 399):
            if abs(t - T) < dt / 2:
                rows.append([T, -(-3 * f1[0] + 4 * f1[1] - f1[2]) / (2 * dr), T / np.log(2 * T)])
    table("A_cylinder_gradient", ["ct/a", "|phi_r|/q", "(ct/a)/ln(2ct/a)"], rows)
    return dict(cyl_grad_10=rows[2][1], cyl_grad_100=rows[4][1], cyl_grad_300=rows[5][1], cyl_asym_300=rows[5][2])


JOBS = dict(front=front, collide=collide, slab=slab, pulse=pulse, cylinder=cylinder)
if __name__ == "__main__":
    names = sys.argv[1:] or list(JOBS)
    with ProcessPoolExecutor(5) as ex:
        res = {}
        for r in [ex.submit(JOBS[n]) for n in names]:
            res |= {k: float(v) for k, v in r.result().items()}
    print(res)
    if len(names) == len(JOBS):
        save("A_sim", res)
