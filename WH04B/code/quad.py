"""偶パリティ摂動の二次作用を、φ 一定面の3次元計量から直接導く(results/quad.json)。

φ=φ(x) のユニタリーゲージ。L = √-h 𝒩 [a2(x,𝒩) + a4(x,𝒩)(K²-K_ijK^ij) + b4(x,𝒩) ³R]。
摂動:h_tt=-N²e^{2a}, h_AB=R²e^{2z}γ_AB, 𝒩=1+n, N_t=χ, N_A=∂_A α。残るゲージは無い(ℓ≥2)。
a,z,n,α ∝ cos ωt、χ ∝ sin ωt とし、時間平均の2倍と球面平均(∫P²で規格化)をとる。
展開:a4/𝒩 = p0-G n+p2 n²/2、𝒩a2 = A0+A1 n+A2 n²/2、𝒩b4 = b4+B1 n+B2 n²/2。
角度の座標は u=cosθ、v=1/(1-u²) を独立な生成元として多項式環で計算し、最後に約す。ε の3次以上は捨てる。
"""
import sympy as sp
from bg import save
from sympy.polys.rings import ring

NAMES = 'N Ni R Ri kt k om p0 G p2 A0 A1 A2 b4 B1 B2 J a z n chi al a1 z1 u v C S'
Rg, *gens = ring(NAMES.split(), sp.QQ)
N, Ni, R, Ri, kt, k, om, p0, G, p2, A0, A1, A2, b4, B1, B2, Jg, a, z, n, chi, al, a1, z1, u, v, C, S = gens
F = (a, z, n, chi, al, a1, z1)
ZERO, ONE = Rg(0), Rg(1)


class Se:
    """ε について2次までの級数。"""
    def __init__(self, c0=ZERO, c1=ZERO, c2=ZERO):
        self.c = [Rg(q) for q in (c0, c1, c2)]

    def __add__(self, o):
        o = o if isinstance(o, Se) else Se(o)
        return Se(*[p + q for p, q in zip(self.c, o.c)])
    __radd__ = __add__

    def __neg__(self):
        return Se(*[-q for q in self.c])

    def __sub__(self, o):
        return self + (-o if isinstance(o, Se) else Se(-Rg(o)))

    def __mul__(self, o):
        if not isinstance(o, Se):
            return Se(*[q*o for q in self.c])
        p, q = self.c, o.c
        return Se(p[0]*q[0], p[0]*q[1] + p[1]*q[0], p[0]*q[2] + p[1]*q[1] + p[2]*q[0])
    __rmul__ = __mul__


def D(f, i):
    if isinstance(f, Se):
        return Se(*[D(q, i) for q in f.c])
    if i == 0:
        return om*(C*f.diff(S) - S*f.diff(C))
    if i == 1:
        return f.diff(u) + 2*u*v*v*f.diff(v)
    return ZERO


def legendre(l):
    p = sp.Poly(sp.legendre(l, sp.Symbol('u')), sp.Symbol('u'))
    return sum((Rg(c)*u**m for (m,), c in p.terms()), ZERO)


def lagr(l):
    P = legendre(l)
    s2 = 1 - u*u
    half = sp.QQ(1, 2)
    exp = lambda f: Se(1, f, f*f*half)
    fa, fz = a*C*P, z*C*P
    ln = [2*fa, 2*fz, 2*fz]                                  # h_i = base_i exp(ε ln_i)
    base, inv = [-N**2, R**2*v, R**2*s2], [-Ni**2, Ri**2*s2, Ri**2*v]
    dlb = [ZERO, 2*u*v, -2*u*v]                              # ∂_u ln|base_i|
    h = [b*exp(q) for b, q in zip(base, ln)]
    hi = [b*exp(-q) for b, q in zip(inv, ln)]
    dl = lambda i, m: Se(dlb[i] if m == 1 else ZERO, D(ln[i], m))
    I = range(3)

    def gam(i, j, m):
        r = Se()
        if i == j:
            r = r + dl(i, m)*half
        if i == m:
            r = r + dl(i, j)*half
        if j == m:
            r = r - dl(j, i)*h[j]*hi[i]*half
        return r
    g = [[[gam(i, j, m) for m in I] for j in I] for i in I]
    V = [Se(0, chi*S*P), Se(0, al*C*P.diff(u)), Se()]
    DV = [[D(V[j], i) - sum((g[m][i][j]*V[m] for m in I), Se()) for j in I] for i in I]
    ed = [Se(kt, a1*C*P), Se(k, z1*C*P), Se(k, z1*C*P)]
    ex = [[(ed[i] if i == j else Se()) - (DV[i][j] + DV[j][i])*hi[i]*half for j in I] for i in I]
    tr = sum((ex[i][i] for i in I), Se())
    E = tr*tr - sum((ex[i][j]*ex[j][i] for i in I for j in I), Se())
    ric = Se()
    for j in I:
        r = Se()
        for i in I:
            r = r + D(g[i][j][j], i) - D(g[i][j][i], j)
            for m in I:
                r = r + g[i][i][m]*g[m][j][j] - g[i][j][m]*g[m][j][i]
        ric = ric + r*hi[j]
    nn = n*C*P
    L = N*R**2*exp(fa + 2*fz)*(Se(p0, -G*nn, p2*nn*nn*half)*E + Se(A0, A1*nn, A2*nn*nn*half) + Se(b4, B1*nn, B2*nn*nn*half)*ric)
    q = L.c[2]
    # ⟨C²⟩=⟨S²⟩ → 1(2倍の規格化)、⟨CS⟩=0。N·Ni=R·Ri=1。v を分母に戻して約し、u で積分
    iu, iv, iC, iS = 24, 25, 26, 27
    M = max(m[iv] for m in q)
    acc = {}
    for m, c in q.items():
        if (m[iC], m[iS]) not in ((2, 0), (0, 2)):
            assert (m[iC], m[iS]) == (1, 1)
            continue
        mm = list(m[:24])
        for i, j in ((0, 1), (2, 3)):
            s = min(mm[i], mm[j])
            mm[i] -= s
            mm[j] -= s
        d = acc.setdefault(tuple(mm), {})
        d[(m[iu], m[iv])] = d.get((m[iu], m[iv]), 0) + c
    us = sp.Symbol('u')
    out = {}
    for mm, d in acc.items():
        num = sp.Poly(sum(sp.Rational(c.numerator, c.denominator)*us**i*(1 - us**2)**(M - j) for (i, j), c in d.items()), us)
        quo, rem = sp.div(num, sp.Poly((1 - us**2)**M, us))
        assert rem.is_zero, mm
        val = sp.integrate(quo.as_expr(), (us, -1, 1))*sp.Rational(2*l + 1, 2)
        if val:
            out[mm] = val
    return out


def main():
    Ls = {l: lagr(l) for l in (1, 2, 3, 4)}
    J = sp.Symbol('J')
    sy = sp.symbols(NAMES)
    tot = 0
    for m in sorted(set().union(*Ls.values())):
        f = sp.expand(sp.interpolate([(l*(l + 1), Ls[l].get(m, 0)) for l in (1, 2, 3)], J))
        assert f.subs(J, 20) == Ls[4].get(m, 0), m            # ℓ=4 は当てはめに使わない検査
        t = sp.prod(s**i for s, i in zip(sy, m)).subs({sy[1]: 1/sy[0], sy[3]: 1/sy[2]})
        tot += f*t
    fs = sy[17:24]
    p = sp.Poly(sp.expand(tot), *fs)
    for m, c in p.terms():
        print(sp.prod(q**i for q, i in zip(fs, m)), ':', sp.factor(c))
    save('quad', {'L2': str(sp.expand(tot)), 'fields': [str(f) for f in fs]})


if __name__ == '__main__':
    main()
