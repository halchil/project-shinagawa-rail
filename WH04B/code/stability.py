"""二次作用(quad.json)から拘束を消去し、偶パリティ2自由度の L = v'ᵀGv' + v'ᵀMv + vᵀVv を各点で得る。

係数は x の級数として厳密に扱う(記号の式の膨張と、差分の誤差を避ける)。式は文献の式を使わずに導く。
"""
import json

import sympy as sp
from bg import OUT, Jet, mp, mpf

_q = json.loads((OUT/'quad.json').read_text(encoding='utf8'))
_sy = {s: sp.Symbol(s) for s in 'N R kt k om p0 G p2 A0 A1 A2 b4 B1 B2 J a z n chi al a1 z1'.split()}
_fs = [_sy[s] for s in _q['fields']]
_poly = sp.Poly(sp.sympify(_q['L2'], locals=_sy), *_fs)
_args = [_sy[s] for s in 'N R kt k om p0 G p2 A0 A1 A2 b4 B1 B2 J'.split()]
_terms = [(m, sp.lambdify(_args, c, 'math')) for m, c in _poly.terms()]
_ix = {'a': (0, 0), 'z': (1, 0), 'n': (2, 0), 'chi': (3, 0), 'al': (4, 0), 'a1': (0, 1), 'z1': (1, 1)}
_names = _q['fields']


class Form:
    """二次形式 Σ c·f^(i) g^(j)。鍵は ((f,i),(g,j)) を整列したもの。"""
    def __init__(self):
        self.t = {}

    def add(self, p, q, c):
        key = (min(p, q), max(p, q))
        self.t[key] = self.t[key] + c if key in self.t else c

    def subst(self, f, lin):
        """f^(i) を Σ_j c_j g^(j) で置き換える。lin は {(g,j):Jet}。"""
        tab = {0: lin}

        def get(i):
            if i not in tab:
                prev, new = get(i - 1), {}
                for (g, j), c in prev.items():
                    for key, val in (((g, j), c.d()), ((g, j + 1), c)):
                        new[key] = new[key] + val if key in new else val
                tab[i] = new
            return tab[i]
        out = Form()
        for (p, q), c in self.t.items():
            P = get(p[1]) if p[0] == f else {p: None}
            Q = get(q[1]) if q[0] == f else {q: None}
            for a, ca in P.items():
                for b, cb in Q.items():
                    v = c
                    if ca is not None:
                        v = v*ca
                    if cb is not None:
                        v = v*cb
                    out.add(a, b, v)
        return out


def form(co, w2, J):
    w = mp.sqrt(mpf(w2))
    N, R = co['N'], co['R']
    k, kt = R.d()/R, N.d()/N
    vals = [N, R, kt, k, w] + [co[s] for s in 'p0 G p2 A0 A1 A2 b4 B1 B2'.split()] + [mpf(J)]
    F = Form()
    for m, fn in _terms:
        idx = [_ix[_names[i]] for i, e in enumerate(m) for _ in range(e)]
        F.add(idx[0], idx[1], fn(*vals))
    return F


def reduce(co, w2, J, info=None):
    """(Gmat, Mmat, Vmat):L=v'ᵀGv'+v'ᵀMv+vᵀVv、v=(n̂,ψ)。"""
    F = form(co, w2, J)
    a = 0
    # a は乗数:a'X → -aX'
    aa = F.t.pop(((a, 0), (a, 0)))
    aa = aa - F.t.pop(((a, 0), (a, 1))).d()*mpf('0.5')
    con = {}

    def put(key, c):
        con[key] = con[key] + c if key in con else c
    for key in [q for q in F.t if q[0][0] == a or q[1][0] == a]:
        c = F.t.pop(key)
        (p, q) = key if key[0][0] == a else key[::-1]
        if p[1] == 0:
            put(q, c)
        else:
            put(q, -c.d())
            put((q[0], q[1] + 1), -c)
    # χ を消去
    c2 = F.t.pop(((3, 0), (3, 0)))
    lin = {}
    for key in [q for q in F.t if (3, 0) in q]:
        c = F.t.pop(key)
        lin[key[0] if key[1] == (3, 0) else key[1]] = c
    for p, cp in lin.items():
        for q, cq in lin.items():
            F.add(p, q, -(cp*cq)/(4*c2))
    # α=ψ-κz'+μn(ψ の番号は 5)。拘束から z'', z', n' を消す
    J = mpf(J)
    N, R = co['N'], co['R']
    k = R.d()/R
    one = Jet([1] + [0]*(len(N.c) - 1))
    ka, mu = -2*R*R/J, 2*co['G']*R*R*k/(J*co['p0'])
    sub = {(5, 0): one, (1, 1): ka, (2, 0): mu}
    Fc = Form()
    for q, c in con.items():
        Fc.add((9, 0), q, c)
    Fc = Fc.subst(4, sub)
    con = {p[0]: c for p, c in Fc.t.items()}
    cz = con.pop((1, 0))
    rest = {q: abs(c.v) for q, c in con.items() if q in ((1, 1), (1, 2), (2, 1))}
    zsub = {q: -(c/cz) for q, c in con.items() if q not in rest}
    F = F.subst(4, sub).subst(1, zsub)
    if info is not None:
        info.update(aa=abs(aa.v), rest=rest, cz=cz.v)
    n, p = 2, 5
    A, B = F.t[((n, 1), (n, 1))], F.t[((n, 1), (p, 2))]
    C2 = F.t[((p, 2), (p, 2))]
    if info is not None:
        info['square'] = abs((B*B - 4*A*C2).v)/abs(4*A*C2).v if False else abs((B*B - 4*A*C2).v)/(abs((B*B).v) + mpf(10)**-60)
    F = F.subst(n, {(6, 0): one, (p, 1): -(B/(2*A))})
    # ψ'' を部分積分で下げる
    G, M, V = {}, {}, {}

    def acc(d, key, c):
        d[key] = d[key] + c if key in d else c
    lead = F.t.pop(((p, 2), (p, 2)))
    if info is not None:
        info['psi2'] = abs(lead.v)
    for (q, r), c in F.t.items():
        if (p, 2) in (q, r):
            o = q if r == (p, 2) else r
            if o == (6, 1):
                if info is not None:
                    info['mix'] = abs(c.v)
                continue
            if o == (p, 1):
                acc(G, (p, p), -c.d()*mpf('0.5'))
            else:                                       # c ψ'' o → -c'ψ'o - cψ'o'
                acc(M, (p, o[0]), -c.d())
                acc(G, (min(p, o[0]), max(p, o[0])), -c)
        elif q[1] + r[1] == 2:
            acc(G, (min(q[0], r[0]), max(q[0], r[0])), c)
        elif q[1] + r[1] == 1:
            d, o = (q, r) if q[1] else (r, q)
            acc(M, (d[0], o[0]), c)
        else:
            acc(V, (min(q[0], r[0]), max(q[0], r[0])), c)
    ids = (6, p)
    z = Jet([0]*4)
    # M の対称部分を V に移す
    sym = lambda D: mp.matrix(2, 2)
    Gm, Vm = mp.matrix(2, 2), mp.matrix(2, 2)
    for i, f in enumerate(ids):
        for j, g in enumerate(ids):
            key = (min(f, g), max(f, g))
            h = 1 if i == j else mpf('0.5')
            Gm[i, j] = G.get(key, z).v*h
            Vm[i, j] = V.get(key, z).v*h
    for f, i in ((6, 0), (p, 1)):
        Vm[i, i] -= M.get((f, f), z).d().v/2
    m12, m21 = M.get((6, p), z), M.get((p, 6), z)
    Vm[0, 1] -= (m12 + m21).d().v/4
    Vm[1, 0] = Vm[0, 1]
    q12 = (m21 - m12).v/2
    return Gm, q12, Vm


def speeds(co, J=mpf(10)**12):
    """高周波の速さの2乗。K=ω² の係数。動径:det(c²N²K+G)=0、角度:det(c²(N²/R²)J K+V0)=0(計量の光速で規格化)。"""
    info = {}
    G1, _, V1 = reduce(co, 1, J, info)
    G2, _, V2 = reduce(co, 2, J)
    K = V2 - V1
    V0 = V1 - K
    N, R = co['N'].v, co['R'].v

    def roots(X, scale):
        A = K[0, 0]*K[1, 1] - K[0, 1]**2
        B = K[0, 0]*X[1, 1] + K[1, 1]*X[0, 0] - 2*K[0, 1]*X[0, 1]
        Cc = X[0, 0]*X[1, 1] - X[0, 1]**2
        d = mp.sqrt(B*B - 4*A*Cc)
        return sorted([(-B + d)/(2*A)*scale, (-B - d)/(2*A)*scale], key=lambda q: mp.re(q))
    det = K[0, 0]*K[1, 1] - K[0, 1]**2
    info['dG'] = max(abs(q) for q in (G2 - G1))/max(abs(q) for q in G1)
    return dict(K11=K[0, 0], detK=det, ghost_free=bool(K[0, 0] > 0 and det > 0), cr2=roots(G1, 1/N**2), ca2=roots(V0, R*R/(N*N*J)), info=info)


def original_system(co, w2, J):
    """拘束を (n,χ,α) について元の系のまま解き、y=(a,z,Pa,Pz) の一階系 y'=My の M を返す。
    M が有界なら、その点で全ての解が正則で、(n,χ,α) も有界。"""
    F = form(co, w2, J)
    ids = [(0, 0), (1, 0), (0, 1), (1, 1), (2, 0), (3, 0), (4, 0)]
    H = mp.zeros(7)
    for (p, q), c in F.t.items():
        i, j = ids.index(p), ids.index(q)
        H[i, j] += c.v
        H[j, i] += c.v
    A, B, D_ = H[0:4, 0:4], H[0:4, 4:7], H[4:7, 4:7]
    det1 = mp.det(D_)
    Q = A - B*mp.inverse(D_)*B.T
    qq, qd, dd = Q[0:2, 0:2], Q[0:2, 2:4], Q[2:4, 2:4]
    di = mp.inverse(dd)
    M = mp.zeros(4)
    M[0:2, 0:2], M[0:2, 2:4] = -di*qd.T, di
    M[2:4, 0:2], M[2:4, 2:4] = qq - qd*di*qd.T, qd*di
    return M, det1, mp.det(dd)


def radial(co):
    """ℓ=0:L=𝒜 ζ̇² - ℬ ζ'² - 𝒱 ζ²。ゲージ a=0、運動量拘束 Γk n = a4(ζ'+(k-kt)ζ)。喉以外の点で使う。"""
    res = []
    for w2 in (0, 1):
        F = form(co, w2, 0).t
        N, R = co['N'], co['R']
        k, kt = R.d()/R, N.d()/N
        al, be = co['p0']/(co['G']*k), co['p0']*(k - kt)/(co['G']*k)       # n = al z' + be z
        z, z1, n = (1, 0), (1, 1), (2, 0)
        nz, nz1, nn = F[(z, n)], F[(z1, n)] if (z1, n) in F else F[(n, z1)], F[(n, n)]
        c11 = F[(z1, z1)] + nz1*al + nn*al*al
        c01 = F[(z, z1)] + nz*al + nz1*be + 2*nn*al*be
        c00 = F[(z, z)] + nz*be + nn*be*be
        res.append((c11.v, (c00 - c01.d()*mpf('0.5')).v))
    (b0, v0), (b1, v1) = res
    return v1 - v0, -b0, -v0
