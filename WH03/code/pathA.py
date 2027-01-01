"""経路A:対称性を代入しない4次元作用の一次変分。

各点で g, ∂g, ∂∂g, ∂φ, ∂∂φ の配列から Christoffel・Riemann・ε 縮約を成分計算し、√-g L を評価する。
変分は複素ステップ (g+iεδg) で取る。縮約ラグランジアン、部分積分、境界項の式は使わない。
"""
import itertools

import mpmath as mp
import numpy as np

EPS = np.zeros((4,)*4)
for p in itertools.permutations(range(4)):
    EPS[p] = np.linalg.det(np.eye(4)[list(p)])


def theory_functions(X, a, b1, branch_sign=1.0, f5="derived"):
    """喉側の枝 (3ky>2) で y(X) を解き、G_i と G_iX を返す。w=sqrt(-X)/y なので桁落ちしない。"""
    k = np.sqrt(2)*b1
    yv = np.full(X.shape, 1/k, complex)
    for _ in range(60):
        yv = yv - (X + yv**2 - k*yv**3)/(2*yv - 3*k*yv**2)
    assert np.all(3*k*yv.real > 2)
    w = np.sqrt(-X)/yv*branch_sign
    J = 3*k*yv - 2
    s2 = np.sqrt(2)
    G2 = 8*a*yv**4*w
    G3 = -32*a/k**2*(w - w**3/3)
    G4 = (1 - 4*a*yv**2)*w
    G4X = (-8*a*yv*w - (1 - 4*a*yv**2)*k/(2*w))/(yv*J)
    G5 = -8*a*(np.log1p(-w) - np.log1p(w))
    G5X = -8*a/(yv**2*J*w)
    F4 = b1*(1 - 2*k*yv)*(4*a*yv**2 + 1)/(2*s2*yv**3*J*w**5)
    F5 = -s2*a*b1*(1 - 2*k*yv)/(3*yv**(5 if f5 == "printed" else 3)*J*w**7)
    return G2, G3, G4, G4X, G5, G5X, F4, F5


def density(g, dg, ddg, dp, ddp, fun):
    """√-g L。配列の先頭軸は点。dg[...,m,n,c]=∂_c g_mn, ddg[...,m,n,c,d]。"""
    es = lambda s, *x: np.einsum(s, *x, optimize=True)
    gi = np.linalg.inv(g)
    Gl = 0.5*(np.einsum("...mnc->...mnc", dg) + np.einsum("...mcn->...mnc", dg) - np.einsum("...ncm->...mnc", dg))
    # Gl[m,n,c] = Γ_{m,nc} = (∂_c g_mn + ∂_n g_mc - ∂_m g_nc)/2
    Gu = es("...am,...mnc->...anc", gi, Gl)
    dGl = 0.5*(np.einsum("...mncd->...mncd", ddg) + np.einsum("...mcnd->...mncd", ddg) - np.einsum("...ncmd->...mncd", ddg))
    # R_{mnab} = ∂_a Γ_{m,nb} - ∂_b Γ_{m,na} - Γ^e_{ma}... : 第一種の公式
    t = np.einsum("...mnba->...mnab", dGl)
    q = es("...ema,...enb->...mnab", Gu, Gl)
    Riem = t - np.swapaxes(t, -1, -2) - q + np.swapaxes(q, -1, -2)
    Ric = es("...ma,...mnab->...nb", gi, Riem)
    Rs = es("...nb,...nb->...", gi, Ric)
    P = ddp - es("...anc,...a->...nc", Gu, dp)          # ∇∇φ
    Pm = es("...am,...mb->...ab", gi, P)                # φ^a_b
    up = es("...am,...m->...a", gi, dp)
    X = -0.5*es("...a,...a->...", up, dp)
    G2, G3, G4, G4X, G5, G5X, F4, F5 = fun(X)
    tr = np.einsum("...aa->...", Pm)
    P2 = es("...ab,...bc->...ac", Pm, Pm)
    t2 = np.einsum("...aa->...", P2)
    t3 = es("...ab,...ba->...", P2, Pm)
    Pu = es("...am,...mb->...ab", Pm, gi)
    Ein = Ric - 0.5*g*Rs[..., None, None]
    L = G2 - G3*tr + G4*Rs + G4X*(tr**2 - t2) + G5*es("...ab,...ab->...", Ein, Pu) \
        - G5X/6*(tr**3 - 3*tr*t2 + 2*t3)
    det = np.linalg.det(g)
    # ε^{μνρσ}=[μνρσ]/√-g。上付き二つの積は [..][..]/(-det) = -[..][..]/det
    E = -1/det
    pp = dp[..., :, None]*dp[..., None, :]
    # ε^{μνρσ} ε^{αβγδ} φ_μ φ_α φ_νβ (φ_ργ g_σδ , φ_ργ φ_σδ)
    H = es("mnrs,abcd,...ma,...nb->...rscd", EPS, EPS, pp, P)
    L = L + F4*E*es("...rscd,...rc,...sd->...", H, P, g) + F5*E*es("...rscd,...rc,...sd->...", H, P, P)
    return np.sqrt(-det)*L


def background_jets(bg, ls, scalar="even"):
    """mpmath の背景から倍精度の (f, f', f'') を作る。"""
    out = []
    with mp.workdps(40):
        for l in ls:
            T = bg.taylor(mp.mpf(float(l)), 2)
            out.append([[float(c) for c in t[:3]] for t in T])
    return np.array(out)                                 # [l, field(N,A,R,φ'), order]


def assemble(J, th_):
    """J: [n,4,3], th_: θ → g,dg,ddg,dp,ddp (座標 t,l,θ,ϕ)"""
    n = len(th_)
    N, A, R, p = (J[:, i, :] for i in range(4))
    sq = lambda f: (f[:, 0]**2, 2*f[:, 0]*f[:, 1], 2*(f[:, 1]**2 + f[:, 0]*f[:, 2]))
    g, dg, ddg = np.zeros((n, 4, 4), complex), np.zeros((n, 4, 4, 4), complex), np.zeros((n, 4, 4, 4, 4), complex)
    for i, f, s in ((0, N, -1), (1, A, 1), (2, R, 1)):
        v = sq(f)
        g[:, i, i], dg[:, i, i, 1], ddg[:, i, i, 1, 1] = s*v[0], s*v[1], s*v[2]
    v = sq(R)
    s2, d1, d2 = np.sin(th_)**2, np.sin(2*th_), 2*np.cos(2*th_)
    g[:, 3, 3] = v[0]*s2
    dg[:, 3, 3, 1], dg[:, 3, 3, 2] = v[1]*s2, v[0]*d1
    ddg[:, 3, 3, 1, 1], ddg[:, 3, 3, 2, 2] = v[2]*s2, v[0]*d2
    ddg[:, 3, 3, 1, 2] = ddg[:, 3, 3, 2, 1] = v[1]*d1
    dp, ddp = np.zeros((n, 4), complex), np.zeros((n, 4, 4), complex)
    dp[:, 1], ddp[:, 1, 1] = p[:, 0], p[:, 1]
    return g, dg, ddg, dp, ddp


def poly_bump(x, c, hw, n, tilt):
    """(1-z^2)^n (1+tilt z) と1,2階微分。|z|<1 の外では 0。"""
    z = (x - c)/hw
    b, b1, b2 = (1 - z*z)**n, -2*n*z*(1 - z*z)**(n-1), -2*n*(1 - z*z)**(n-1) + 4*n*(n-1)*z*z*(1 - z*z)**(n-2)
    f, f1, f2 = b*(1 + tilt*z), b1*(1 + tilt*z) + b*tilt, b2*(1 + tilt*z) + 2*b1*tilt
    return np.array([f, f1/hw, f2/hw**2])


def first_variation(bg, seed, L=1.0, nl=20, nt=12, nth=16, nph=12, comps="all", lam=None, step=1e-25,
                    cut=0.0, f5="derived", center=0.0):
    """非対称な試験テンソル δg_{μν}(t,l,θ,ϕ), δφ に対する δ∫√-g L d^4x と、喉での値から計算する予測の材料。

    台:|l|<L, 時間 |t|<1.3, θ∈(0.5,2.4), ϕ∈(1,3.2)。球対称でも静的でもない。"""
    rng = np.random.default_rng(seed)
    x, wx = np.polynomial.legendre.leggauss(nl)
    lp, wl = cut + (L - cut)*(x + 1)/2, (L - cut)*wx/2
    ls, wls = np.concatenate([-lp[::-1], lp]), np.concatenate([wl[::-1], wl])
    if center:                                            # 喉を含まない台(対照)
        ls, wls = center + L*x, L*wx
    gl = lambda c, h, n: (lambda q: (c + h*q[0], h*q[1]))(np.polynomial.legendre.leggauss(n))
    ts, wt = gl(0, 1.3, nt)
    ths, wth = gl(1.45, .95, nth)
    phs, wph = gl(2.1, 1.1, nph)
    JB = background_jets(bg, ls)
    names = [(i, j) for i in range(4) for j in range(i, 4)] + ["phi"]
    use = names if comps == "all" else comps
    T = {}
    for nm in names:                                     # 乱数の順序を成分選択に依存させない
        c = rng.uniform(-.6, .6, 4)
        amp = rng.uniform(.5, 1.5)*rng.choice([-1, 1])
        T[nm] = (amp, c)
    tb = {}
    for nm in use:
        amp, c = T[nm]
        tb[nm] = (amp*poly_bump(ts, 0, 1.3, 6, c[0]), poly_bump(ls, center, L, 6, c[1]),
                  poly_bump(ths, 1.45, .95, 6, c[2]), poly_bump(phs, 2.1, 1.1, 6, c[3]))
    tot = 0.0
    absint = 0.0
    fun = lambda X: theory_functions(X, float(bg.a), float(bg.b1), 1.0, f5)
    I = np.stack(np.meshgrid(range(nt), range(nth), range(nph), indexing="ij"), -1).reshape(-1, 3)
    W3 = wt[I[:, 0]]*wth[I[:, 1]]*wph[I[:, 2]]
    prof = []
    for il in range(len(ls)):
        J = np.repeat(JB[il:il+1], len(I), 0)
        g, dg, ddg, dp, ddp = assemble(J, ths[I[:, 1]])
        for nm in use:
            f = [tb[nm][0][:, I[:, 0]], np.repeat(tb[nm][1][:, il:il+1], len(I), 1), tb[nm][2][:, I[:, 1]], tb[nm][3][:, I[:, 2]]]
            def D(*o):
                return f[0][o[0]]*f[1][o[1]]*f[2][o[2]]*f[3][o[3]]
            e = np.eye(4, dtype=int)
            v0, v1 = D(0, 0, 0, 0), [D(*e[c]) for c in range(4)]
            v2 = [[D(*(e[c] + e[d])) for d in range(4)] for c in range(4)]
            if nm == "phi":
                for c in range(4):
                    dp[:, c] += 1j*step*v1[c]
                    for d in range(4):
                        ddp[:, c, d] += 1j*step*v2[c][d]
            else:
                for (m, n_) in {nm, nm[::-1]}:
                    g[:, m, n_] += 1j*step*v0
                    for c in range(4):
                        dg[:, m, n_, c] += 1j*step*v1[c]
                        for d in range(4):
                            ddg[:, m, n_, c, d] += 1j*step*v2[c][d]
        d = density(g, dg, ddg, dp, ddp, fun).imag/step
        v = float(np.sum(W3*d))
        prof.append(v)
        tot += wls[il]*v
        absint += wls[il]*float(np.sum(W3*np.abs(d)))
    # l=0 での ∫dt dθ dϕ の材料(予測は run 側で P_N,P_R と組み合わせる)
    mom = {}
    l0 = {nm: 0.0 if center else poly_bump(np.array([0.0]), 0, L, 6, T[nm][1][1])[0][0] for nm in use}
    for nm in use:
        a3 = float(np.sum(wt*tb[nm][0][0]))*float(np.sum(wph*tb[nm][3][0]))*l0[nm]
        sth = np.sin(ths)
        mom[str(nm)] = dict(sin=a3*float(np.sum(wth*sth*tb[nm][2][0])), invsin=a3*float(np.sum(wth/sth*tb[nm][2][0])))
    return dict(total=tot, abs=absint, throat=mom, l=ls.tolist(), profile=prof)


def predict(mom, P_N, P_R, N0, R0):
    """接合条件からの予測。δN=-δg_tt/2N, δR は θθ と ϕϕ の平均。"""
    z = dict(sin=0.0, invsin=0.0)
    tt, hh, pp = (mom.get(k, z) for k in ("(0, 0)", "(2, 2)", "(3, 3)"))
    return -2*(P_N*(-tt["sin"]/(2*N0)) + P_R*(hh["sin"] + pp["invsin"])/(4*R0))
