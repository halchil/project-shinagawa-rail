"""ℓ=0 の低周波モード。𝒜ω²ζ+(ℬζ')'-𝒱ζ=0 を ω²=-Ω² で解き、両端で減衰する解を探す。

喉では 𝒜,ℬ,𝒱~1/x² で、解の指数は 0 と 3(どちらも正則)。偶は指数0、奇は指数3の解。
検査:GR+ファントムの Ellis 解。
"""
import sys

import numpy as np
from bg import Geo, mp, save
from models import DD, ellis
from scipy.integrate import solve_ivp
from scipy.interpolate import CubicSpline
from scipy.optimize import brentq
from stability import radial


def table(kind, n=121, lmax=400.0):
    """s=asinh(ℓ/ℓ_c) の等間隔格子で ℓ²(𝒜,ℬ,𝒱) と dx/dℓ を作る。"""
    s = np.linspace(np.arcsinh(0.004), np.arcsinh(lmax), n)
    ls = np.sinh(s)
    out = []
    for l in ls:
        with mp.workdps(40):
            if kind[0] == 'ellis':
                co, A = ellis(mp.mpf(float(l)), n=9), 1
            else:
                g = Geo(*kind[1:3])
                co, A = DD(g, *kind[3:5]).coeff(mp.mpf(float(l)), 9), g.dxdl(mp.mpf(float(l)))
            a, b, v = radial(co)
            out.append([float(a*l*l), float(b*l*l), float(v*l*l), float(A)])
    out = np.array(out)
    return spl(s, out)


def spl(s, out):
    cs = CubicSpline(s, out)
    return s, out, (cs, cs.derivative())


def mismatch(tab, Om2, parity, lm=1.5, l0=0.006, L=None, rtol=1e-9):
    """偏角 θ(ζ=ρcosθ, dζ/dx=ρsinθ)を両側から lm まで積分し、sin(θ1-θ2) を返す。"""
    cs, dcs = tab[2]
    L = L or min(390.0, max(15.0, 14/np.sqrt(Om2)))

    def co(l):
        s, h = np.arcsinh(l), np.hypot(1, l)
        a, b, v, A = cs(s)
        return (v + Om2*a)/b, (dcs(s)[1]/h/b - 2/l)/A, A             # q=(𝒱+Ω²𝒜)/ℬ, ℬ'/ℬ

    def rhs(l, y):
        q, be, A = co(l)
        c, s = np.cos(y[0]), np.sin(y[0])
        return [A*(-s*s - be*s*c + q*c*c)]
    q, be, A = co(l0)
    x = A*l0
    t0 = np.arctan(-q*x) if parity == 0 else np.arctan2(3, x)
    y1 = solve_ivp(rhs, (l0, lm), [t0], method='LSODA', rtol=rtol, atol=1e-11).y[0, -1]
    q, be, A = co(L)
    y2 = solve_ivp(rhs, (L, lm), [-np.arctan(np.sqrt(max(q, 1e-9)) + be/2)], method='LSODA', rtol=rtol, atol=1e-11).y[0, -1]
    return np.sin(y1 - y2)


def modes(tab, lo=3e-3, hi=1e2, n=36):
    res = []
    for par in (0, 1):
        g = np.geomspace(lo, hi, n)
        f = [mismatch(tab, q, par) for q in g]
        for i in range(n - 1):
            if f[i]*f[i + 1] < 0:
                r = [brentq(lambda q, k=k: mismatch(tab, q, par, **k), g[i]*.97, g[i + 1]*1.03, xtol=1e-9*g[i]) for k in ({}, dict(l0=0.012), dict(lm=0.8))]
                res.append(dict(parity='even' if par == 0 else 'odd', Omega2=r[0], check=r[1:]))
    return res


def main(name):
    if name == 'ellis':
        out = dict(name='Ellis r0=1', modes=modes(table(('ellis',))))
    else:
        a, lam, L, m = name.split('_')
        k = ('D', a, lam, float(L), float(m))
        tab = table(k)
        out = dict(name=name, alpha=a, lam=lam, L=L, m=m, AB_positive=bool((tab[1][:, :2] > 0).all()), V_negative=bool((tab[1][:, 2] < 0).all()), modes=modes(tab), coarse=modes(spl(tab[0][::2], tab[1][::2]), n=30))
    save(f'lowfreq_{name}', out)
    print(out)


if __name__ == '__main__':
    main(sys.argv[1])
