"""4次元の計算。(1) 共変密度と ADM 形の差が全微分であること、(2) 喉を含む非対称な有限振幅変分の両側差分商、
(3) 非球対称な φ 変分が作る極大点での 1/ρ³ の特異性。対称性を課した縮約作用は使わない。"""
import sys

import mpmath as mp
import numpy as np

from core import BG, save, theory

ES = lambda s, *x: np.einsum(s, *x, optimize=True)
tr = lambda a: np.einsum("...aa->...", a)


def curvature(g, d, dd):
    """逆計量、Γ^a_bc、Ricci。d[c,m,n]=∂_c g_mn、任意の次元。"""
    gi = np.linalg.inv(g)
    low = .5*(np.einsum("...cmn->...mnc", d) + np.einsum("...ncm->...mnc", d) - d)
    dl = .5*(np.einsum("...ecmn->...emnc", dd) + np.einsum("...encm->...emnc", dd) - dd)
    G = ES("...am,...mnc->...anc", gi, low)
    dgi = -ES("...am,...emn,...nb->...eab", gi, d, gi)
    dG = ES("...eam,...mnc->...eanc", dgi, low) + ES("...am,...emnc->...eanc", gi, dl)
    c = np.einsum("...aac->...c", G)
    ric = np.einsum("...aanc->...nc", dG) - np.einsum("...caan->...nc", dG) + ES("...e,...enc->...nc", c, G) - ES("...anb,...bca->...nc", G, G)
    return gi, G, ric


def cov(g, d, dd, f, ff, a, k):
    gi, G, ric = curvature(g, d, dd)
    H = ff - ES("...anc,...a->...nc", G, f)
    M = gi@H
    up = ES("...am,...m->...a", gi, f)
    X = -.5*ES("...a,...a->...", up, f)
    P = up[..., :, None]*f[..., None, :]
    rm = gi@ric
    rs, M2 = tr(rm), M@M
    e1, t2, t3 = tr(M), tr(M2), tr(M2@M)
    e2, e3 = (e1**2 - t2)/2, (e1**3 - 3*e1*t2 + 2*t3)/6
    # F4, F5 は w^-5, w^-7 で増幅されるので、勾配に直交する成分 h M h だけで評価する(桁落ち対策)
    p0 = tr(P)
    h = np.eye(4) - P/p0[..., None, None]
    m = h@M@h
    m2 = m@m
    q1, q2, q3 = tr(m), tr(m2), tr(m2@m)
    G2, G3, G4, G4X, G5, G5X, F4, F5 = theory(X, a, k)
    L = G2 - G3*e1 + G4*rs + 2*G4X*e2 + G5*(tr(rm@M) - rs*e1/2) - G5X*e3 - F4*p0*(q1**2 - q2) - F5*p0*(q1**3 - 3*q1*q2 + 2*q3)
    return np.sqrt(-np.linalg.det(g))*L, X


def adm(g, d, dd, f1, a, k):
    """φ=φ(l) のゲージでの ADM 形。f1=φ'(l)。"""
    gi, G, _ = curvature(g, d, dd)
    ix = [0, 2, 3]
    s3 = np.ix_(ix, ix)
    h, dh = g[(...,) + s3], d[(...,) + np.ix_(ix, ix, ix)]
    hi, _, r3 = curvature(h, dh, dd[(...,) + np.ix_(ix, ix, ix, ix)])
    lap = 1/np.sqrt(gi[..., 1, 1])
    K = hi@(-lap[..., None, None]*G[..., 1, :, :][(...,) + s3])
    r3 = hi@r3
    X = -.5*f1**2/lap**2
    y = 1/k + 0*X
    for _ in range(25):
        y = y - (y*y*(1 - k*y) + X)/(2*y - 3*k*y*y)
    w = np.sqrt(-X)/y
    sg = np.sign(f1)
    s, s0 = sg*np.sqrt(2)*y, sg*np.sqrt(2)/k
    k1, k2, k3 = tr(K), tr(K@K), tr(K@K@K)
    rs = tr(r3)
    L = 2*a*s**4*w + w*(1 - 2*a*s*s)*rs - 8*a/3*(s**3 - s0**3)*k1 + (1 + 2*a*s*s)/w*(k1**2 - k2) \
        - 4*a/3*s/w**2*(k1**3 - 3*k1*k2 + 2*k3) - 8*a*(s - s0)*(tr(r3@K) - rs*k1/2)
    return np.sqrt(-np.linalg.det(g))*L


def bump(x, c, h, tilt=0.):
    z = (x - c)/h
    q = 1 - z*z
    b = [q**6, -12*z*q**5, -12*q**5 + 120*z*z*q**4]
    return np.array([b[0]*(1 + tilt*z), (b[1]*(1 + tilt*z) + b[0]*tilt)/h, (b[2]*(1 + tilt*z) + 2*b[1]*tilt)/h**2])


def gl(c, h, n):
    x, w = np.polynomial.legendre.leggauss(n)
    return c + h*x, h*w


class Bg4:
    def __init__(self, bg):
        self.bg = bg
        self.c = {}

    def arrays(self, l, th):
        key = float(l)
        if key not in self.c:
            with mp.workdps(45):
                N, A, R, p = self.bg.jet(mp.mpf(key))
            sq = lambda f: [float(x) for x in (f[0]**2, 2*f[0]*f[1], 2*(f[1]**2 + f[0]*f[2]))]
            self.c[key] = sq(N), sq(A), sq(R), [float(x) for x in p]
        N, A, R, p = self.c[key]
        n = len(th)
        g, d, dd = np.zeros((n, 4, 4)), np.zeros((n, 4, 4, 4)), np.zeros((n, 4, 4, 4, 4))
        for j, s, q in ((0, -1, N), (1, 1, A), (2, 1, R)):
            g[:, j, j], d[:, 1, j, j], dd[:, 1, 1, j, j] = (s*x for x in q)
        s2, c2 = np.sin(th)**2, np.sin(2*th)
        g[:, 3, 3], d[:, 1, 3, 3], d[:, 2, 3, 3] = R[0]*s2, R[1]*s2, R[0]*c2
        dd[:, 1, 1, 3, 3], dd[:, 2, 2, 3, 3] = R[2]*s2, 2*R[0]*np.cos(2*th)
        dd[:, 1, 2, 3, 3] = dd[:, 2, 1, 3, 3] = R[1]*c2
        f, ff = np.zeros((n, 4)), np.zeros((n, 4, 4))
        f[:, 1], ff[:, 1, 1] = p[0], p[1]
        return g, d, dd, f, ff


NAMES = [(i, j) for i in range(4) for j in range(i, 4)]


def setup(seed, n, center, half):
    """乱数で決めた非対称な試験テンソル。δg_{l i} は l、δφ は l² の因子をもつ(δK_ij(0)=0)。"""
    rng = np.random.default_rng(seed)
    if center == 0:
        x, w = gl(half/2, half/2, n[0])
        ls, wl = np.concatenate([-x[::-1], x]), np.concatenate([w[::-1], w])
    else:
        ls, wl = gl(center, half, n[0])
    ax = [gl(0, 1.1, n[1]), gl(1.5, .9, n[2]), gl(2, 1, n[3])]
    I = np.stack(np.meshgrid(*(range(q) for q in n[1:]), indexing="ij"), -1).reshape(-1, 3)
    wt = ax[0][1][I[:, 0]]*ax[1][1][I[:, 1]]*ax[2][1][I[:, 2]]
    prof = {}
    for nm in NAMES + ["phi"]:
        t = rng.uniform(-.5, .5, 3)
        amp = rng.uniform(.4, 1)*rng.choice([-1, 1])
        b = bump(ls, center, half)
        if center == 0:
            if nm == "phi":
                b, amp = np.array([ls**2*b[0], 2*ls*b[0] + ls**2*b[1], 2*b[0] + 4*ls*b[1] + ls**2*b[2]]), amp*.05
            elif 1 in nm and nm != (1, 1):
                b = np.array([ls*b[0], b[0] + ls*b[1], 2*b[1] + ls*b[2]])
        elif nm == "phi":
            amp = 0.                                                 # ADM との比較では φ=φ(l)
        prof[nm] = (amp*b, bump(ax[0][0], 0, 1.1, t[0])[:, I[:, 0]], bump(ax[1][0], 1.5, .9, t[1])[:, I[:, 1]], bump(ax[2][0], 2, 1, t[2])[:, I[:, 2]])
    return ls, wl, ax[1][0][I[:, 1]], wt, prof


def perturb(arr, prof, i, s, only=None, slope=None):
    g, d, dd, f, ff = (x.copy() for x in arr)
    e = np.eye(4, dtype=int)
    for nm, (b, T, H, F) in prof.items():
        if only and nm not in only:
            continue
        D = lambda o: s*T[o[0]]*b[o[1], i]*H[o[2]]*F[o[3]]
        for c in range(4):
            if nm == "phi":
                f[:, c] += D(e[c])
            for q in range(4):
                if nm == "phi":
                    ff[:, c, q] += D(e[c] + e[q])
                else:
                    for m in {nm, nm[::-1]}:
                        dd[:, c, q, m[0], m[1]] += D(e[c] + e[q])
            if nm != "phi":
                for m in {nm, nm[::-1]}:
                    d[:, c, m[0], m[1]] += D(e[c])
        if nm != "phi":
            for m in {nm, nm[::-1]}:
                g[:, m[0], m[1]] += D([0, 0, 0, 0])
    return g, d, dd, f, ff


def adm_check(j):
    """喉を含まない台。[S_cov - S_ADM] が非対称な有限変形で変わらない。積分点を増やして差の収束を見る。"""
    bg = BG(".3", ".4")
    s, center, seed = ((.15, .8, 3), (-.15, -.8, 4))[j]
    B, out = Bg4(bg), []
    for n in ((14, 8, 10, 8), (20, 11, 14, 11)):
        ls, wl, th, wt, prof = setup(seed, n, center, .5)
        dc = da = 0.
        for i, l in enumerate(ls):
            arr = B.arrays(l, th)
            new = perturb(arr, prof, i, s)
            dc += wl[i]*np.sum(wt*(cov(*new, bg.fa, bg.fk)[0] - cov(*arr, bg.fa, bg.fk)[0]))
            da += wl[i]*np.sum(wt*(adm(*new[:3], new[3][:, 1], bg.fa, bg.fk) - adm(*arr[:3], arr[3][:, 1], bg.fa, bg.fk)))
        out.append(dict(s=s, center=center, seed=seed, n=n, dS_cov=float(dc), dS_adm=float(da), diff=float(dc - da)))
    save(f"adm_check_{j}", out)


def finite4d(seed):
    """喉を含む台。10成分の δg と δφ=O(l²)。両側差分商と、喉での値からの予測。"""
    out = []
    for a, lam in ((".3", ".4"), ("1.5", ".6")):
        bg = BG(a, lam)
        B = Bg4(bg)
        ls, wl, th, wt, prof = setup(seed, (22, 10, 14, 10), 0, .6)
        ang = lambda nm, p: float(np.sum(wt*prof[nm][1][0]*prof[nm][2][0]*prof[nm][3][0]*np.sin(th)**p))*float(prof[nm][0][0, 0]*0 + AMP(prof[nm][0], ls))
        pred = -2*float(bg.PN)*(-ang((0, 0), 1))/(2*float(bg.u0)) - 2*float(bg.PR)*(ang((2, 2), 1) + ang((3, 3), -1))/(4*float(bg.r0))
        for s in (1e-2, 1e-3):
            q, xm = {}, -np.inf
            for e in (1, -1):
                t = 0.
                for i, l in enumerate(ls):
                    arr = B.arrays(l, th)
                    v, X = cov(*perturb(arr, prof, i, e*s), bg.fa, bg.fk)
                    xm = max(xm, float(X.max()))
                    t += wl[i]*np.sum(wt*(v - cov(*arr, bg.fa, bg.fk)[0]))
                q[e] = float(t/(e*s))
            out.append(dict(alpha=a, lam=lam, seed=seed, s=s, plus=q[1], minus=q[-1], mean=(q[1] + q[-1])/2, predicted=float(pred), X_max=xm))
    save(f"finite4d_{seed}", out)


def AMP(b, ls):
    """l=0 での値:amp·bump(0)=amp。台の中の任意の点から戻す。"""
    z = ls/.6
    i = len(ls)//2
    return b[0, i]/(1 - z[i]**2)**6


def aspherical():
    """φ=φ0(l)+s sinθcosϕ(静的)。極大点 (l=0, θ=π/2, ϕ=0) のまわりで ρ³<√-g L> が零にならない。"""
    out = []
    xs, wx = np.polynomial.legendre.leggauss(16)
    az = np.linspace(0, 2*np.pi, 32, endpoint=False) + .1
    U = np.array([(np.sqrt(1 - c*c)*np.cos(q), np.sqrt(1 - c*c)*np.sin(q), c) for c in xs for q in az])
    W = np.repeat(wx, 32)*2*np.pi/32
    for a, lam in ((".3", ".4"), ("1.5", ".6"), ("1e-9", ".4")):
        bg = BG(a, lam)
        B = Bg4(bg)
        A0, r0 = float(bg.fields(mp.mpf("1e-5"))[1]), float(bg.r0)
        for s in (.02, -.02):
            for rho in (4e-3, 2e-3, 1e-3):
                tot = 0.
                for u, w in zip(U, W):
                    l, th, ph = rho*u[2]/A0, np.array([np.pi/2 + rho*u[0]/r0]), rho*u[1]/r0
                    if s < 0:
                        ph += np.pi                                   # s<0 では極大は反対側
                    g, d, dd, f, ff = B.arrays(l, th)
                    st, ct, sp, cp = np.sin(th), np.cos(th), np.sin(ph), np.cos(ph)
                    f[:, 2] += s*ct*cp
                    f[:, 3] += -s*st*sp
                    ff[:, 2, 2] += -s*st*cp
                    ff[:, 2, 3] += -s*ct*sp
                    ff[:, 3, 2] += -s*ct*sp
                    ff[:, 3, 3] += -s*st*cp
                    v, X = cov(g, d, dd, f, ff, bg.fa, bg.fk)
                    tot += w*float(v[0])/(A0*r0*r0)
                # 解析:φ≈-x·Hx/2、w≈b1|Hx|、k1k2=detH (x·Hx)/|Hx|^4、K_tt 方向の曲率 k_t=n^l ∂_l N/N
                h = np.array([abs(s)/r0**2, abs(s)/r0**2, abs(float(bg.cphi))/A0**2])
                Hx, u0, b1 = U*h, float(bg.u0), float(bg.b1)
                nH, qf = np.sqrt((Hx**2).sum(1)), (U*Hx).sum(1)
                kk, q = h.prod()*qf/nH**4, bg.fa/b1**2
                kt = Hx[:, 2]/nH*U[:, 2]*float(bg.ur0/bg.r0)/u0/A0**2
                pred = u0*np.sum(W*(2*(1 + 2*q)*kk/(b1*nH) + 8*bg.fa*kt*kk/(b1**3*nH**2)))
                out.append(dict(alpha=a, lam=lam, s=s, rho=rho, rho3_mean=tot*rho**3, predicted=float(pred)))
    save("aspherical", out)


if __name__ == "__main__":
    mp.mp.dps = 30
    j = sys.argv[1]
    if j == "aspherical":
        aspherical()
    else:
        dict(f=finite4d, a=adm_check)[j[0]](int(j[1:]))
