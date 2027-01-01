"""検算と候補の評価。python code/checks.py <job>。結果は results/<job>.json。"""
import importlib.util
import pathlib
import sys

import numpy as np
import sympy as sp
from bg import Geo, Jet, mp, mpf, save

ROOT = pathlib.Path(__file__).resolve().parents[1]
f_ = lambda v: float(mp.re(v))


# ---------------------------------------------------------------- 喉での方程式(仮説 H)
def job_throat():
    """X=0 で正則な G2..G5,F4,F5(φ,X) の E_N,E_A,E_R,E_φ を φ'(0)=0 の喉で評価する。値を先に代入しない。"""
    x, Xs, Ps = sp.symbols('x X P')
    r0, R2, N0, N2, p2, R4, N4, p4 = sp.symbols('r0 R2 N0 N2 p2 R4 N4 p4')
    N, A, R, f = [sp.Function(q)(x) for q in 'NARf']
    fn = {q: sum(sp.Symbol(f'{q}_{i}{j}')*Ps**i*Xs**j for i in range(3) for j in range(3)) for q in ('G2', 'G3', 'G4', 'G5', 'F4', 'F5')}
    D = lambda q: sp.diff(q, x)
    s, al, be = D(f)/A, D(N)/(N*A), D(R)/(R*A)
    m0, m1, m2 = al*s, D(s)/A, be*s
    NN, RR = D(D(N)/A)/(N*A), D(D(R)/A)/(R*A)
    X = -s**2/2
    g = {q: v.subs({Xs: X, Ps: f}) for q, v in fn.items()}
    G4X, G5X = [sp.diff(fn[q], Xs).subs({Xs: X, Ps: f}) for q in ('G4', 'G5')]
    e2 = m0*m1 + 2*m0*m2 + 2*m1*m2 + m2**2
    e3 = m1*(2*m0*m2 + m2**2) + m0*m2**2
    ric = -2*(NN + 2*RR + 2*al*be + be**2 - 1/R**2)
    ein = (2*RR + be**2 - 1/R**2)*m0 + (2*al*be + be**2 - 1/R**2)*m1 + 2*(NN + RR + al*be)*m2
    T = {'G2': g['G2'], 'G3': -g['G3']*(m0 + m1 + 2*m2), 'G4': g['G4']*ric + 2*G4X*e2, 'G5': g['G5']*ein - G5X*e3,
         'F4': 4*X*g['F4']*(2*m0*m2 + m2**2), 'F5': 12*X*g['F5']*m0*m2**2}
    ser = {N: N0 + N2*x**2/2 + N4*x**4/24, A: sp.Integer(1), R: r0 + R2*x**2/2 + R4*x**4/24, f: p2*x**2/2 + p4*x**4/24}

    def at0(q):
        for n in (4, 3, 2, 1):
            q = q.subs({sp.Derivative(F, (x, n)): sp.diff(v, x, n).subs(x, 0) for F, v in ser.items()})
        return q.subs({F: v.subs(x, 0) for F, v in ser.items()})
    out = {}
    for t, L in T.items():
        L = N*A*R**2*L
        out[t] = {}
        for nm, q in zip('NARp', (N, A, R, f)):
            E = sp.diff(L, q) - D(sp.diff(L, D(q))) + D(D(sp.diff(L, sp.diff(q, x, 2))))
            out[t][nm] = str(sp.factor(at0(E.doit())))
    # 3成分の両立条件(G2, G4 の寄与だけが残る)
    a, G4, G4p = sp.symbols('G2_00 G4_00 G4_10')
    tot = {k: sum(sp.sympify(out[t][k]) for t in ('G2', 'G3', 'G4', 'G5', 'F4', 'F5')) for k in 'NAR'}
    so = sp.solve([tot['A'], tot['N']], [a, G4p], dict=True)[0]
    out['compat'] = str(sp.factor(sp.simplify(tot['R'].subs(so))))
    out['solution'] = {str(k): str(sp.factor(v)) for k, v in so.items()}
    save('throat', out)


# ---------------------------------------------------------------- 4次元テンソルによる独立な計算
def job_tensor():
    """対角の縮約式と、明示した計量から計算した4次元の曲率・∇∇φ・ε 縮約を、有理数の点で厳密に比べる。"""
    t, x, th, ph = co = sp.symbols('t x theta phi_')
    res = []
    for N, A, R, f, x0 in ((1 + x**2/5, 1 + x/7 + x**2/9, 2 + x**2/3 + x**3/11, x + x**2/4 + x**3/6, sp.Rational(2, 5)),
                           (2 - x/3 + x**2, 1 + x**2/4, 3 + x/2 + x**2/7, x**2/2 - x**3/5, sp.Rational(-1, 3))):
        g = sp.diag(-N**2, A**2, R**2, R**2*sp.sin(th)**2)
        gi = g.inv()
        I = range(4)
        Ga = [[[sum(gi[i, l]*(sp.diff(g[l, j], co[k]) + sp.diff(g[l, k], co[j]) - sp.diff(g[j, k], co[l])) for l in I)/2 for k in I] for j in I] for i in I]
        Ric = sp.Matrix(4, 4, lambda j, k: sum(sp.diff(Ga[i][j][k], co[i]) - sp.diff(Ga[i][j][i], co[k]) + sum(Ga[i][i][l]*Ga[l][j][k] - Ga[i][k][l]*Ga[l][j][i] for l in I) for i in I))
        sb = {x: x0, th: sp.pi/3}
        ev = lambda q: sp.nsimplify(sp.simplify(q.subs(sb)))
        Ric, gn, gin = Ric.applyfunc(ev), g.applyfunc(ev), gi.applyfunc(ev)
        dphi = [sp.diff(f, c) for c in co]
        DD_ = sp.Matrix(4, 4, lambda i, j: sp.diff(f, co[i], co[j]) - sum(Ga[l][i][j]*dphi[l] for l in I)).applyfunc(ev)
        dp = sp.Matrix([ev(sp.sympify(q)) for q in dphi])
        Rs = sum(gin[i, i]*Ric[i, i] for i in I)
        mix = gin*DD_
        up = gin*dp
        X = -(dp.T*up)[0]/2
        box = mix.trace()
        # 縮約式
        d = lambda q, n=1: ev(sp.diff(q, x, n))
        n_, a_, r_ = ev(N), ev(A), ev(R)
        s = d(f)/a_
        kt, k = d(N)/(n_*a_), d(R)/(r_*a_)
        NN = ev(sp.diff(sp.diff(N, x)/A, x)/(N*A))
        RR = ev(sp.diff(sp.diff(R, x)/A, x)/(R*A))
        m1 = ev(sp.diff(sp.diff(f, x)/A, x)/A)
        m0, m2 = kt*s, k*s
        ein = (2*RR + k**2 - 1/r_**2)*m0 + (2*kt*k + k**2 - 1/r_**2)*m1 + 2*(NN + RR + kt*k)*m2
        G = Ric - gn*Rs/2
        Gdd = sum((gin*G*gin)[i, j]*DD_[i, j] for i in I for j in I)
        # n=∂φ/√(-2X):K²-K_ijK^ij と ³R を4次元の量だけで
        v = mix*up                                        # φ^μ_ν φ^ν
        fvf = (dp.T*v)[0]
        vv = (v.T*gn*v)[0]
        two = (mix*mix).trace()
        KK = ((box**2 - two) + (2*box*fvf - 2*vv)/(2*X))/(-2*X)
        Rnn = (up.T*Ric*up)[0]/(-2*X)
        R3 = Rs - 2*Rnn + KK
        # ε 縮約(F4, F5)
        eps4 = eps5 = 0
        from sympy import LeviCivita
        from itertools import permutations
        for p in permutations(I):
            for q in permutations(I):
                sg = LeviCivita(*p)*LeviCivita(*q)
                if p[3] == q[3]:
                    eps4 += sg*up[p[0]]*dp[q[0]]*mix[p[1], q[1]]*mix[p[2], q[2]]
                eps5 += sg*up[p[0]]*dp[q[0]]*mix[p[1], q[1]]*mix[p[2], q[2]]*mix[p[3], q[3]]
        pairs = {'R4': (Rs, -2*(NN + 2*RR + 2*kt*k + k**2 - 1/r_**2)), 'box': (box, m0 + m1 + 2*m2),
                 'e2': ((box**2 - two)/2, m0*m1 + 2*m0*m2 + 2*m1*m2 + m2**2), 'Gdd': (Gdd, ein),
                 'KK': (KK, 2*(2*kt*k + k*k)), 'R3': (R3, 2/r_**2),
                 'eps4': (eps4, -2*X*2*(2*m0*m2 + m2**2)), 'eps5': (eps5, -2*X*6*m0*m2**2),
                 'Gxx': (G[1, 1]*gin[1, 1], k**2 + 2*k*kt - 1/r_**2)}
        res.append({q: [str(sp.nsimplify(a)), str(sp.simplify(a - b))] for q, (a, b) in pairs.items()})
    save('tensor', res)


# ---------------------------------------------------------------- 既存稿(WH-03B)の点検
def job_wh03b():
    sp_ = importlib.util.spec_from_file_location('wh03b_core', ROOT.parent/'WH03B/code/core.py')
    c = importlib.util.module_from_spec(sp_)
    mk = pathlib.Path.mkdir
    sp_.loader.exec_module(c)
    assert mk
    b = c.BG('.3', '.4')
    out = dict(m2PN=float(-2*b.PN), m2PR=float(-2*b.PR), r0=float(b.r0))
    q = {}
    for nm, v in (('N', {'N': (1, 0, 0)}), ('R', {'R': (1, 0, 0)})):
        q[nm] = {str(s): c.dS(b, v, s)/s for s in (1e-2, -1e-2, 1e-3, -1e-3)}
    out['quotients'] = q
    out['slope_N'] = {str(s): c.dS(b, {'N': (0, 1, 0)}, s)/s for s in (.1, .01, 1e-3)}
    # F5:縮退条件 X G5X F4 = 3 F5 (G4-2X G4X) と、印刷式(y⁵)の残差
    deg = []
    for y in (0.05, 0.07, 0.08):
        k = b.fk
        X = np.array([-(y*y)*(1 - k*y)])
        yy = np.array([1/k])
        for _ in range(60):
            yy = yy - (yy*yy*(1 - k*yy) + X)/(2*yy - 3*k*yy*yy)
        G2, G3, G4, G4X, G5, G5X, F4, F5 = [np.atleast_1d(v) for v in c.theory(X, b.fa, k)]
        l, r3 = X*G5X*F4, 3*F5*(G4 - 2*X*G4X)
        deg.append(dict(y=float(yy[0]), y3=float((l/r3 - 1)[0]), y5=float((l/(r3/yy**2) - 1)[0])))
    out['degeneracy'] = deg
    # 式(15)の点検:N→N+εℓχ。各項の |ℓ| の次数(局所的な傾き)と、差分商の一様有界性
    J = c.bg_arrays(b, np.array([1e-4, 1e-3]))
    orders = {}
    for eps in (0.0, 0.1):
        tab = []
        for i, l in enumerate((1e-4, 1e-3)):
            N, N1 = J[i, 0, 0] + eps*l, J[i, 0, 1] + eps
            A, A1, R, R1 = J[i, 1, 0], J[i, 1, 1], J[i, 2, 0], J[i, 2, 1]
            p1, p2 = J[i, 3, 0], J[i, 3, 1]
            s = p1/A
            m0, m1, m2 = N1/(N*A)*s, (p2 - p1*A1/A)/A**2, R1/(R*A)*s
            X = np.array([-s*s/2])
            G2, G3, G4, G4X, G5, G5X, F4, F5 = [float(np.atleast_1d(v)[0]) for v in c.theory(X, b.fa, b.fk)]
            tab.append(dict(DtDt=N*N*m0, DthDth=m2, G4X_m0m1=G4X*2*m0*m1, G4X_m1m2=G4X*4*m1*m2, G5X_e3=G5X*(m1*(2*m0*m2 + m2*m2) + m0*m2*m2),
                            F4_m0m2=8*X[0]*F4*m0*m2, F4_m2m2=4*X[0]*F4*m2*m2, F5=12*X[0]*F5*m0*m2*m2))
        orders[str(eps)] = {q: dict(order=float(np.log10(abs(tab[1][q]/tab[0][q]))), value=float(tab[0][q])) for q in tab[0]}
    out['orders'] = orders
    ls = np.concatenate([-np.geomspace(1e-5, .9, 60)[::-1], np.geomspace(1e-5, .9, 60)])
    L0 = c.Ls(b, ls, {}, 0, 1.0)
    out['sup_quotient'] = {str(s): float(np.max(np.abs(c.Ls(b, ls, {'N': (0, 1, 0)}, s, 1.0) - L0))/s) for s in (.2, .1, .01, 1e-3)}
    save('wh03b', out)


# ---------------------------------------------------------------- E1 の X の折り返しと、一価性の試験
def job_fold():
    g = Geo('.3', '.4')

    def sX(r):                           # |dφ/dx|(E1)
        u = g.u(r)
        return (1 - u)/(r*u)*mp.sqrt(g.g(r))
    rf = mp.findroot(lambda q: mp.diff(sX, q), 3.6)
    rows = []
    for l in ('0.02', '0.1', '0.3', '0.6', '0.9'):
        r1 = mp.sqrt(g.r0**2 + mpf(l)**2)
        if r1 >= rf:
            continue
        s = sX(r1)
        r2 = mp.findroot(lambda q: sX(q) - s, (rf*mpf('1.2'), rf*4), solver='anderson', tol=1e-25) if l not in ('0.02',) else mp.findroot(lambda q: sX(q)/s - 1, mp.sqrt(1/s))
        rat = lambda r: g.u(r)/mp.sqrt(g.g(r))
        rows.append(dict(l=f_(mpf(l)), r_in=f_(r1), r_out=f_(r2), X=f_(-s*s/2), a4_in=f_(rat(r1)), a4_out=f_(rat(r2))))
    rs = [mpf(q) for q in np.geomspace(float(g.r0)*1.0001, 300, 400)]
    v = [sX(q) for q in rs]
    turns = sum((v[i + 1] - v[i])*(v[i] - v[i - 1]) < 0 for i in range(1, len(v) - 1))
    save('fold', dict(r_fold=f_(rf), l_fold=f_(mp.sqrt(rf**2 - g.r0**2)), X_min=f_(-sX(rf)**2/2), turns=int(turns), pairs=rows))


# ---------------------------------------------------------------- パラメータ領域
def job_param():
    """D=r0²(R''/R-N''/N)|喉 と、a4,b4>0 の必要条件 rS>3M(r>r0 の全域)。"""
    rows = []
    with mp.workdps(25):
        for lam in np.linspace(.02, .98, 49):
            amax = 1/(lam*(2 - lam))**3
            for q in np.concatenate([[1e-4], np.linspace(.02, .98, 25), [.9999]]):
                g = Geo(repr(float(q*amax)), repr(float(lam)))
                r = np.geomspace(float(g.r0), float(g.r0)*30, 400)
                rS = np.sqrt(r*r + 8*float(g.a)/r)
                F0 = g.g_r(g.r0)*g.r0/2
                rows.append([float(lam), float(q), float(g.D()), float(F0), float(rS.min()), float(rS[0]), float(g.r0)])
    a = np.array(rows)
    g = Geo('.3', '.4')
    h0 = (1 - g.lam)**2
    closed = g.g_r(g.r0)*g.r0/2/h0*(1 - 3/(g.r0*g.S(g.r0)))
    mono = [bool(r[4] > 3) for r in rows]
    save('param', dict(rows=rows, Dmax=float(a[:, 2].max()), F0max=float(a[:, 3].max()), D_base=float(g.D()), D_closed=float(closed), F0_base=float(g.g_r(g.r0)*g.r0/2),
                       disagree=int(sum((r[2] > 0) != m for r, m in zip(rows, mono))), n=len(rows), n_pos=int((a[:, 2] > 0).sum()),
                       lam_c_alpha0=float(1 - 1/np.sqrt(3))))


# ---------------------------------------------------------------- 候補の背景方程式
def residuals(co, F_of, l):
    """φ 一定面の一次形 L=NAR²[a2+2a4(2k_t k+k²)+2b4/R²] を、係数の 𝒩 依存性(A→A𝒩)も含めて変分する。
    φ の方程式は J_φ-流束(シフト対称)または Noether 恒等式の残りで調べる。"""
    N, R, a4, b4, A0, A1, G, B1 = (co[q] for q in ('N', 'R', 'p0', 'b4', 'A0', 'A1', 'G', 'B1'))
    k, kt = R.d()/R, N.d()/N
    q = 2*(2*k*kt + k*k)
    E_N = R*R*A0 + 2*b4 + 2*a4*R.d()*R.d() - 4*(a4*R*R.d()).d()
    E_A = N*R*R*(A1 - G*q + 2*B1/(R*R))
    E_R = 2*N*R*A0 + 4*a4*N.d()*R.d() - 4*(a4*(N.d()*R + N*R.d())).d()
    aniso = (N*R*R*a4*(k - kt)).d() - b4*N
    noe = N.d()*E_N + R.d()*E_R - E_A.d()                 # = -φ'E_φ
    sc = [abs((R*R*A0).v) + abs(2*b4.v) + abs((4*(a4*R*R.d()).d()).v), abs((N*R*R*A1).v) + abs((2*N*B1).v), abs((2*N*R*A0).v) + abs((4*(a4*(N.d()*R + N*R.d())).d()).v)]
    return [f_(abs(E.v)/s) for E, s in zip((E_N, E_A, E_R), sc)] + [f_(abs(aniso.v)/abs(b4.v)), f_(abs(noe.v)/(abs((N.d()*E_N).v) + abs((A0*R*R.d()).v) + mpf(10)**-20))]


def job_background():
    """E_R と異方性の式は C の構成に使っていない。E_φ は Noether 恒等式から。精度を変えて残差を比べる。"""
    from models import C, DD
    out = {}
    pts = ['0', '1e-6', '0.01', '0.5', '-0.5', '2', '10', '-10', '100', '1000']
    for dps in (20, 35, 50):
        with mp.workdps(dps):
            g = Geo('.3', '.4')
            c, d = C(g, 0), DD(g, 3, '0.1')
            for nm, m in (('C', c), ('D', d)):
                out.setdefault(nm, {})[dps] = [dict(l=l, res=residuals(m.coeff(mpf(l), 10), None, l)) for l in pts]
    save('background', out)


def job_candC():
    from models import C
    from stability import speeds
    rows = []
    for a, lam, b in (('.3', '.4', 0), ('.3', '.4', -5), ('.3', '.4', 30), ('.05', '.2', 0), ('.01', '.41', 0)):
        c = C(Geo(a, lam), b)
        for l in ('0.01', '0.5', '2', '10', '100'):
            q = c.coeff(mpf(l), 12)
            s = speeds(q)
            rows.append(dict(alpha=a, lam=lam, b=b, Q=f_(c.Q), l=float(l), a4=f_(q['p0'].v), b4=f_(q['b4'].v), G=f_(q['G'].v), B1=f_(q['B1'].v), a2=f_(q['A0'].v), s=f_(1/(q['R'].v**2 + b)),
                             detK=f_(s['detK']), ghost_free=s['ghost_free'], cr2=[f_(v) for v in s['cr2']], ca2=[f_(v) for v in s['ca2']]))
    c = C(Geo('.3', '.4'), 0)
    prof = []
    for l in np.concatenate([[0], np.geomspace(.05, 300, 40)]):
        q = c.coeff(mpf(float(l)), 10)
        prof.append([float(l), f_(q['R'].v), f_(q['p0'].v), f_(q['b4'].v), f_(q['A0'].v), f_(q['G'].v), f_(q['B1'].v)])
    # 遠方の展開:(f-1)/s が有限で零でないなら f は √(-X) の一次を含み、X=0 で非解析
    far = []
    for l in (1e3, 1e4):
        q = c.coeff(mpf(l), 10)
        s = 1/q['R'].v**2
        far.append([f_((q['p0'].v - 1)/s), f_((q['b4'].v - 1)/s), f_(q['A0'].v/s**2)])
    # C-tanh:φ=v tanh(x/L) では s が指数関数的に小さく、a4-1~x^-2 が s の冪で書けない
    save('candC', dict(rows=rows, profile=prof, far=far))


def job_candD():
    from models import DD
    from stability import original_system, speeds
    k = int(sys.argv[2])
    sets = [('.3', '.4', 1, '.1'), ('.3', '.4', 3, '.1'), ('.3', '.4', 10, '.1'), ('.3', '.4', 3, '1'), ('.05', '.2', 3, '.1'), ('.3', '.1', 10, '.1')]
    a, lam, L, m = sets[k]
    d = DD(Geo(a, lam), L, m)
    rows = []
    ls = [0, .001, .01, .1, .3, .6, 1, 1.5, 2, 3, 4, 6, 10, 20, 50, 100, 1000]
    for l in ls:
        q = d.coeff(mpf(str(l)), 12)
        M, d1, d2 = original_system(q, mpf(1)/4, 6)
        r = dict(l=l, b4=f_(q['b4'].v), B1=f_(q['B1'].v), Sigma=f_(q['A2'].v), A0=f_(q['A0'].v), det_constraint=f_(d1), det_kin=f_(d2), M=f_(max(abs(v) for v in M)))
        if l:
            s = speeds(q)
            s2 = speeds(q, mpf(10)**9)
            r.update(detK=f_(s['detK']), ghost_free=s['ghost_free'], cr2=[f_(v) for v in s['cr2']], ca2=[f_(v) for v in s['ca2']], im=f_(max(abs(mp.im(v)) for v in s['cr2'] + s['ca2'])),
                     dJ=f_(max(abs(p - w) for p, w in zip(s['ca2'], s2['ca2']))))
        rows.append(r)
    save(f'candD_{k}', dict(alpha=a, lam=lam, L=L, m=m, rows=rows))


# ---------------------------------------------------------------- 喉をまたぐ有限の変分(共変形の作用、二階微分を残す)
def job_variation():
    """C と D の作用を、理論関数を先に固定してから有限に変形した配位で評価する。L=√-g[a2+a4 KK+b4 ³R]、
    ³R=ℛ-2R_nn+KK と KK を4次元の量(二階微分を含む)から組む。喉に作用を足していない。"""
    from models import C, DD
    g = Geo('.3', '.4')
    c, d = C(g, 0), DD(g, 3, '.1')
    from numpy.polynomial import Chebyshev as Ch
    LM = 1.6
    nd = LM*1.03*np.cos(np.pi*(np.arange(36) + .5)/36)
    nd = nd[nd > 0]
    tab = lambda m: [m.coeff(mpf(float(q)), 8) for q in nd]
    tc, td = tab(c), tab(d)
    ev = lambda t, key, n=0: np.array([f_(q[key].c[n])*[1, 1, 2][n] for q in t])
    full = np.concatenate([nd, -nd])
    fit = lambda y, par=1: Ch.fit(full, np.concatenate([y, par*y]), 26, domain=[-LM*1.04, LM*1.04])
    # C の理論関数:s の関数として固定(s0 を少し超える範囲は同じ解析関数の延長)
    sv = 1/ev(tc, 'R')**2
    dom = [float(sv.min()), 2*float(1/g.r0**2) - float(sv.min())]
    fs = {q: Ch.fit(sv, ev(tc, q), 12, domain=[dom[0], float(1/g.r0**2)*1.001]) for q in ('A0', 'p0', 'b4')}
    fiterr = max(float(np.max(np.abs(fs[q](sv) - ev(tc, q)))) for q in fs)
    # D の理論関数:φ の関数(φ の目盛は dφ/dx=1/R²)
    al1 = (ev(td, 'A0') - ev(td, 'A1'))/2
    be_ = (ev(td, 'b4') - ev(td, 'B1'))/2
    Q = np.array([f_((2*(q['R'].d()/q['R'])*(q['N'].d()/q['N']) + (q['R'].d()/q['R'])**2).v) for q in td])
    al2 = (ev(td, 'A2') - 4*Q - 4*be_/ev(td, 'R')**2 - 2*al1)/4
    phx = [f_(g.quad(lambda r: 1/r**2, mpf(float(q)))) for q in nd]
    phi_l = fit(np.array(phx), -1)
    pf = np.array(phx)
    pfull = np.concatenate([pf, -pf])
    fp = lambda y: Ch.fit(pfull, np.concatenate([y, y]), 26, domain=[-pf.max()*1.01, pf.max()*1.01])
    D_ = {q: fp(v) for q, v in dict(al0=ev(td, 'A0'), al1=al1, al2=al2, b=ev(td, 'b4'), be=be_, s=1/ev(td, 'R')**2).items()}
    Nl, Rl = fit(ev(td, 'N')), fit(ev(td, 'R'))
    Al = fit(np.array([f_(g.dxdl(mpf(float(q)))) for q in nd]))
    xg, wg = np.polynomial.legendre.leggauss(160)

    def density(which, l, eps, v):
        z = l/1.5
        q = 1 - z*z
        B0 = np.exp(1 - 1/q)
        g1, g2 = -2*z/q**2, -2/q**2 - 8*z*z/q**3
        bump = [B0, B0*g1/1.5, B0*(g1*g1 + g2)/1.5**2]

        def pert(co):
            p, p1, p2 = co[0] + co[1]*l + co[2]*l*l, co[1] + 2*co[2]*l, 2*co[2]
            return [p*bump[0], p1*bump[0] + p*bump[1], p2*bump[0] + 2*p1*bump[1] + p*bump[2]]
        fld = []
        for nm, F in (('N', Nl), ('A', Al), ('R', Rl), ('phi', phi_l)):
            b = [F(l), F.deriv(1)(l), F.deriv(2)(l)]
            if nm in v:
                b = [p + eps*w for p, w in zip(b, pert(v[nm]))]
            fld.append(b)
        (N, N1, N2), (A, A1, _), (R, R1, R2), (P, P1, P2) = fld
        s = P1/A
        kt, k = N1/(N*A), R1/(R*A)
        NN, RR = (N2 - N1*A1/A)/(N*A*A), (R2 - R1*A1/A)/(R*A*A)
        m0, m1, m2 = kt*s, (P2 - P1*A1/A)/A**2, k*s
        X = -s*s/2
        box, two = m0 + m1 + 2*m2, m0**2 + m1**2 + 2*m2**2
        fvf, vv = s*s*m1, s*s*m1*m1
        KK = ((box**2 - two) + (2*box*fvf - 2*vv)/(2*X))/(-2*X)
        ric4 = -2*(NN + 2*RR + 2*kt*k + k*k - 1/R**2)
        R3 = ric4 - 2*(-(NN + 2*RR)) + KK
        if which == 'C':
            a2, a4, b4 = fs['A0'](s), fs['p0'](s), fs['b4'](s)
        else:
            nu = (s/D_['s'](P))**2 - 1
            a2 = D_['al0'](P) + D_['al1'](P)*nu + D_['al2'](P)*nu**2/2
            a4, b4 = 1.0, D_['b'](P) + D_['be'](P)*nu
        return N*A*R*R*(a2 + a4*KK + b4*R3)

    def dS(which, v, eps):
        l = 1.5*xg
        return float(np.sum(1.5*wg*(density(which, l, eps, v) - density(which, l, 0, v))))
    rng = np.random.default_rng(20270101)
    vs = {'N': {'N': (1, 0, 0)}, 'R': {'R': (1, 0, 0)}, 'R_slope': {'R': (0, 1, 0)}, 'A': {'A': (1, 0, 0)}, 'phi': {'phi': (.03, 0, 0)}, 'phi_slope': {'phi': (0, .03, 0)}}
    for i in range(3):
        vs[f'mix{i}'] = {q: tuple(rng.normal(size=3)*(.03 if q == 'phi' else 1)) for q in ('N', 'A', 'R', 'phi')}
    rows = []
    for w in 'CD':
        for nm, v in vs.items():
            q = {e: (dS(w, v, e) - dS(w, v, -e))/(2*e) for e in (4e-3, 2e-3, 1e-3)}
            rows.append(dict(model=w, dir=nm, one_sided=dS(w, v, 1e-3)/1e-3, central={str(e): t for e, t in q.items()}, richardson=(4*q[1e-3] - q[2e-3])/3))
    save('variation', dict(rows=rows, fit_error=fiterr, seed=20270101))


def job_covariant():
    """C の理論関数を G2,G4,F4 に直す(2212.05969 の規約 a4=G4-2XG4X+4X²F4)。遠方での冪も調べる。"""
    from models import C
    c = C(Geo('.3', '.4'), 0)
    rows = []
    for l in ('0', '1', '5', '30', '300', '3000'):
        q = c.coeff(mpf(l), 12)
        s = 1/q['R'].v**2
        X = -s*s/2
        F4 = (q['p0'].v - q['B1'].v)/(4*X*X)
        rows.append(dict(l=float(l), r=f_(q['R'].v), X=f_(X), G2=f_(q['A0'].v), G4=f_(q['b4'].v), F4=f_(F4), X2F4=f_(X*X*F4)))
    save('covariant', rows)


def job_literature():
    """自前の縮約から得た速さを、arXiv:2212.05969 の式(36)、(61)、(65) と比べる(対応:H=G=2a4, F=2b4,
    H-2F4B²π'^4=2B1, 2HJJ'+Ξπ'=4ΓRR', Σ は本稿の Σ)。"""
    from models import C, DD
    from stability import speeds
    g = Geo('.3', '.4')
    rows = []
    for nm, m, ls in (('C', C(g, 0), ('0.5', '3', '20')), ('D', DD(g, 3, '.1'), ('0.3', '3', '20'))):
        for l in ls:
            q = m.coeff(mpf(l), 14)
            N, R, a4, b4, G, B1 = (q[k] for k in ('N', 'R', 'p0', 'b4', 'G', 'B1'))
            k, kt = R.d()/R, N.d()/N
            Q = 2*(2*k*kt + k*k)
            Sig = Q*q['p2'] + q['A2'] + 2*q['B2']/(R*R)
            P1 = (N*a4*B1/(G*k)).d()/N                           # 文献の P1
            gh = 2*P1 - 2*b4                                      # (69a)
            rad = 2*a4 + 4*a4*kt/k - Sig*a4*a4/(2*G*G*k*k)
            s = speeds(q)
            P4 = 4*N*N*R*G*(k + kt)/(4*a4*B1)
            A = N*N
            F, H = 2*b4, 2*a4
            br = 8*A*A*F/H + (F*P4 - (A.d()*R - 2*A*R.d()))*(F*P4 - (A.d()*R - 2*A*R.d())) + 4*N**3*R**4*F*(P4/(N*R**3)).d()
            detM = -(4*B1*B1*H*H/(16*F*F*A*R*R))*br
            detK = (4*G*R*R.d())*(4*G*R*R.d())*gh/(4*A*F)
            prod = R**4/(A*A)*detM/detK
            other = [v for v in s['cr2'] if abs(v/(a4.v/b4.v) - 1) > 1e-6]
            rows.append(dict(model=nm, l=float(l), noghost=f_(gh.v), detK=f_(s['detK']), cs2=f_(other[0]), cs2_lit=f_(rad.v/gh.v), ct2=f_(a4.v/b4.v),
                             prod=f_(s['ca2'][0]*s['ca2'][1]), prod_lit=f_(prod.v)))
    save('literature_check', rows)


def job_geometry():
    """無地平面、曲率、光線。計量だけの性質で、理論を替えても変わらない。"""
    g = Geo('.3', '.4')
    rows = []
    for l in ('0', '0.5', '2', '10', '100', '1000'):
        N, R = g.NR(mpf(l), 8)
        k, kt = R.d()/R, N.d()/N
        c = [(N.d().d()/N).v, (N.d()*R.d()/(N*R)).v, (R.d().d()/R).v, ((1 - R.d()*R.d())/(R*R)).v]
        rows.append(dict(l=float(l), N=f_(N.v), R=f_(R.v), kretschmann=f_(4*c[0]**2 + 8*c[1]**2 + 8*c[2]**2 + 4*c[3]**2), Rkk=f_(-2*(c[2] - c[1])), A=f_(g.dxdl(mpf(l)))))
    T = 2*mp.quad(lambda q: g.dxdl(q)/g.u(mp.sqrt(g.r0**2 + q*q)), [0, 2, 10], method='gauss-legendre')
    rho = g.r0/(2*g.lam)
    from models import DD
    far = [f_((DD(g).coeff(mpf(l), 8)['b4'].v - 1)*g.R(mpf(l), 4).v**3/rho) for l in (100, 1000, 10000)]
    save('geometry', dict(rows=rows, crossing_time_10M=f_(T), b4_r3_over_rho=far, Nmin=f_(1 - g.lam)))


if __name__ == '__main__':
    globals()['job_' + sys.argv[1]]()
    print(sys.argv[1], 'ok')
