"""対称性を課さない4次元作用の局所変分。喉を含まない台で δ∫√-g L を、点ごとの共変式の複素ステップで求める。

F4, F5 の項は一般化クロネッカーのデルタの恒等式
  ε^{μν..}ε_{αβ..} v_μ v^α M^β_ν... = -n! d/dε e_{n+1}(M+ε v⊗v)
と Newton の恒等式で評価する。縮約作用、部分積分は使わない。"""
import json
import sys

import mpmath as mp
import numpy as np

import model as m
from derive_paths import OUT

ES = lambda s, *x: np.einsum(s, *x, optimize=True)
tr = lambda a: np.einsum("...aa->...", a)


def functions(X, a, k, p):
    y = np.full(X.shape, 1/k, complex)
    for _ in range(60):
        y = y - (y*y*(1 - k*y) + X)/(2*y - 3*k*y*y)
    w = np.sqrt(-X)/y
    J = 3*k*y - 2
    return (8*a*y**4*w, -32*a/k**2*(w - w**3/3), (1 - 4*a*y**2)*w, (-8*a*y*w - (1 - 4*a*y**2)*k/(2*w))/(y*J),
            -8*a*np.log((1 - w)/(1 + w)), -8*a/(y**2*J*w), k*(1 - 2*k*y)*(1 + 4*a*y**2)/(4*y**3*J*w**5),
            -a*k*(1 - 2*k*y)/(3*y**p*J*w**7))


def density(g, d, dd, f, ff, fun):
    """g_mn, d[c,m,n]=∂_c g_mn, dd[c,e,m,n], f_m, ff_mn"""
    gi = np.linalg.inv(g)
    low = .5*(np.einsum("...cmn->...mnc", d) + np.einsum("...ncm->...mnc", d) - np.einsum("...mnc->...mnc", d))    # Γ_{m|nc}
    dl = .5*(np.einsum("...ecmn->...emnc", dd) + np.einsum("...encm->...emnc", dd) - np.einsum("...emnc->...emnc", dd))
    G = ES("...am,...mnc->...anc", gi, low)
    dgi = -ES("...am,...emn,...nb->...eab", gi, d, gi)
    dG = ES("...eam,...mnc->...eanc", dgi, low) + ES("...am,...emnc->...eanc", gi, dl)
    c = np.einsum("...aac->...c", G)
    ric = np.einsum("...aanc->...nc", dG) - np.einsum("...caan->...nc", dG) + ES("...e,...enc->...nc", c, G) - ES("...anb,...bca->...nc", G, G)
    H = ff - ES("...anc,...a->...nc", G, f)
    M = ES("...am,...mb->...ab", gi, H)
    up = ES("...am,...m->...a", gi, f)
    P = up[..., :, None]*f[..., None, :]
    rm = ES("...am,...mb->...ab", gi, ric)
    rs = tr(rm)
    M2 = M@M
    e1, t2, t3 = tr(M), tr(M2), tr(M2@M)
    e2, e3 = (e1**2 - t2)/2, (e1**3 - 3*e1*t2 + 2*t3)/6
    p0, p1, p2, p3 = tr(P), tr(M@P), tr(M2@P), tr(M2@M@P)
    G2, G3, G4, G4X, G5, G5X, F4, F5 = fun(-p0/2)
    L = G2 - G3*e1 + G4*rs + 2*G4X*e2 + G5*(tr(rm@M) - rs*e1/2) - G5X*e3 - 2*F4*(e2*p0 - e1*p1 + p2) - 6*F5*(e3*p0 - e2*p1 + e1*p2 - p3)
    return np.sqrt(-np.linalg.det(g))*L


def bump(x, c, h, tilt):
    z = (x - c)/h
    q = 1 - z*z
    b = [q**6, -12*z*q**5, -12*q**5 + 120*z*z*q**4]
    return np.array([b[0]*(1 + tilt*z), (b[1]*(1 + tilt*z) + b[0]*tilt)/h, (b[2]*(1 + tilt*z) + 2*b[1]*tilt)/h**2])


def background(bg, ls, ext):
    """N²,A²,R² と φ' の (値,1階,2階)。左側は反射で作る。"""
    out = []
    with mp.workdps(30):
        for l in ls:
            q = abs(mp.mpf(float(l)))
            r = lambda x: mp.sqrt(bg.r0**2 + x*x)
            T = [mp.taylor(f, q, 2) for f in (lambda x: bg.u(r(x))**2, lambda x: x*x/(r(x)**2*bg.u(r(x))**2*bg.wi(r(x))),
                                              lambda x: bg.r0**2 + x*x, lambda x: x/r(x)*bg.phi_r(r(x)))]
            T = [[t[0], t[1], 2*t[2]] for t in T]
            if l < 0:
                T = [[t[0], -t[1], t[2]] for t in T[:3]] + [[(1 if ext == "E2" else -1)*c for c in (T[3][0], -T[3][1], T[3][2])]]
            out.append([[float(c) for c in t] for t in T])
    return np.array(out)


def local_variation(a, lam, ext, center, half=.3, p=3, seed=1, n=(20, 10, 12, 10)):
    bg = m.BG(a, lam)
    rng = np.random.default_rng(seed)
    gl = lambda c, h, k: (lambda q: (c + h*q[0], h*q[1]))(np.polynomial.legendre.leggauss(k))
    ls, wl = gl(center, half, n[0])
    ax = [gl(0, 1.1, n[1]), gl(1.5, .9, n[2]), gl(2, 1, n[3])]
    I = np.stack(np.meshgrid(*(range(k) for k in n[1:]), indexing="ij"), -1).reshape(-1, 3)
    wt = ax[0][1][I[:, 0]]*ax[1][1][I[:, 1]]*ax[2][1][I[:, 2]]
    th = ax[1][0][I[:, 1]]
    tl = rng.uniform(-.6, .6, 4)
    B = [bump(ax[0][0], 0, 1.1, tl[0]), bump(ls, center, half, tl[1]), bump(ax[1][0], 1.5, .9, tl[2]), bump(ax[2][0], 2, 1, tl[3])]
    J = background(bg, ls, ext)
    fun = lambda X: functions(X, float(bg.a), float(bg.k), p)
    e = np.eye(4, dtype=int)
    tot, pred, size = 0., 0., 0.
    npt = len(I)
    angular = np.sum(wt*B[0][0][I[:, 0]]*B[2][0][I[:, 1]]*B[3][0][I[:, 2]]*np.sin(th))
    for i in range(len(ls)):
        g, d, dd = np.zeros((npt, 4, 4), complex), np.zeros((npt, 4, 4, 4), complex), np.zeros((npt, 4, 4, 4, 4), complex)
        for q, (j, s) in enumerate(((0, -1), (1, 1), (2, 1))):
            g[:, j, j], d[:, 1, j, j], dd[:, 1, 1, j, j] = (s*c for c in J[i, q])
        s2, c2 = np.sin(th)**2, np.sin(2*th)
        R = J[i, 2]
        g[:, 3, 3], d[:, 1, 3, 3], d[:, 2, 3, 3] = R[0]*s2, R[1]*s2, R[0]*c2
        dd[:, 1, 1, 3, 3], dd[:, 2, 2, 3, 3] = R[2]*s2, 2*R[0]*np.cos(2*th)
        dd[:, 1, 2, 3, 3] = dd[:, 2, 1, 3, 3] = R[1]*c2
        f, ff = np.zeros((npt, 4), complex), np.zeros((npt, 4, 4), complex)
        f[:, 1], ff[:, 1, 1] = J[i, 3, 0], J[i, 3, 1]
        D = lambda o: B[0][o[0]][I[:, 0]]*B[1][o[1]][i]*B[2][o[2]][I[:, 1]]*B[3][o[3]][I[:, 2]]
        h = 1e-30
        g[:, 0, 0] += 1j*h*D([0, 0, 0, 0])                          # δg_tt
        for c in range(4):
            d[:, c, 0, 0] += 1j*h*D(e[c])
            for b in range(4):
                dd[:, c, b, 0, 0] += 1j*h*D(e[c] + e[b])
        v = density(g, d, dd, f, ff, fun).imag/h
        tot += wl[i]*np.sum(wt*v)
        size += wl[i]*np.sum(wt*abs(v))
        # 予測:δN=-δg_tt/2N、δS=∫E_N δN sinθ
        if ext == "E2" and center < 0:
            pred += wl[i]*float(bg.E2N(mp.mpf(ls[i])))*(-B[1][0][i]/(2*np.sqrt(J[i, 0, 0])))*angular
    return dict(alpha=a, lam=lam, ext=ext, center=center, p=p, total=float(tot), predicted=float(pred), size=float(size))


if __name__ == "__main__":
    mp.mp.dps = 30
    cases = [("0.3", "0.4", "E2", -.5, 3), ("0.3", "0.4", "E2", -1.4, 3), ("1.5", "0.6", "E2", -.5, 3), ("0.05", "0.2", "E2", -.5, 3),
             ("0.3", "0.4", "E1", -.5, 3), ("0.3", "0.4", "E1", .5, 3), ("0.3", "0.4", "E1", .5, 5), ("0.3", "0.4", "E2", -.5, 5)]
    r = [local_variation(a, L, e, c, p=p) for a, L, e, c, p in cases]
    (OUT/"local4d.json").write_text(json.dumps(r, indent=1), encoding="utf8")
    print(*r, sep="\n", file=sys.stdout)
