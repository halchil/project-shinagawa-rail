"""E1 の計量(M=1)と、その理論の材料。固有距離 x の Taylor 級数(ジェット)で扱い、喉 x=0 も特別扱いしない。"""
import json
import pathlib

from mpmath import mp, mpf

mp.dps = 50
OUT = pathlib.Path(__file__).resolve().parents[1]/"results"


def save(name, obj):
    OUT.mkdir(exist_ok=True)
    (OUT/f"{name}.json").write_text(json.dumps(obj, indent=1, ensure_ascii=False, default=lambda q: float(q)), encoding="utf8")


class Jet:
    """Σ c_j (x-x0)^j の打ち切り級数。"""
    def __init__(self, c):
        self.c = [mpf(q) for q in c]

    def _o(self, o):
        return o if isinstance(o, Jet) else Jet([o] + [0]*(len(self.c) - 1))

    def __add__(self, o):
        return Jet([p + q for p, q in zip(self.c, self._o(o).c)])
    __radd__ = __add__

    def __neg__(self):
        return Jet([-p for p in self.c])

    def __sub__(self, o):
        return self + (-self._o(o))

    def __rsub__(self, o):
        return self._o(o) - self

    def __mul__(self, o):
        if not isinstance(o, Jet):
            return Jet([p*o for p in self.c])
        n = min(len(self.c), len(o.c))
        return Jet([mp.fsum(self.c[i]*o.c[j - i] for i in range(j + 1)) for j in range(n)])
    __rmul__ = __mul__

    def __truediv__(self, o):
        if not isinstance(o, Jet):
            return Jet([p/o for p in self.c])
        a, b = self.c, o.c
        while abs(b[0]) < mpf(10)**(-mp.dps*0.7) and abs(a[0]) < mpf(10)**(-mp.dps*0.7):   # 共通の零点(喉)を約分
            a, b = a[1:], b[1:]
        q = []
        for j in range(min(len(a), len(b))):
            q.append((a[j] - mp.fsum(q[i]*b[j - i] for i in range(j)))/b[0])
        return Jet(q)

    def __rtruediv__(self, o):
        return self._o(o)/self

    def __pow__(self, n):
        if n < 0:
            return 1/self**(-n)
        r = Jet([1] + [0]*(len(self.c) - 1))
        for _ in range(n):
            r = r*self
        return r

    def sqrt(self):
        r = [mp.sqrt(self.c[0])]
        for j in range(1, len(self.c)):
            r.append((self.c[j] - mp.fsum(r[i]*r[j - i] for i in range(1, j)))/(2*r[0]))
        return Jet(r)

    def d(self):
        return Jet([j*q for j, q in enumerate(self.c)][1:])

    def integ(self, c0):
        return Jet([c0] + [q/(j + 1) for j, q in enumerate(self.c)])

    def atan(self):
        return (self.d()/(1 + self*self)).integ(mp.atan(self.c[0]))

    @property
    def v(self):
        return self.c[0]


sq = lambda q: q.sqrt() if isinstance(q, Jet) else mp.sqrt(q)


class Geo:
    def __init__(self, a, lam):
        self.a, self.lam = mpf(str(a)), mpf(str(lam))
        c = self.lam*(2 - self.lam)
        self.r0 = (1 + mp.sqrt(max(0, 1 - self.a*c**3)))/c

    def S(self, r):
        return sq(1 + 8*self.a/r**3)

    def u(self, r):
        # 1-u² = 4/(r(1+S)):α→0 でも桁落ちしない形
        return sq(1 - 4/(r*(1 + self.S(r))))

    def u_r(self, r):
        S = self.S(r)
        u = self.u(r)
        return (1 - u*u)*(3 - S)/(4*u*S*r)

    def w2(self, r):
        return 1 - self.r0/self.lam*(1 - self.u(r))/r

    def g(self, r):
        """R'^2 = u²w²"""
        return self.u(r)**2*self.w2(r)

    def g_r(self, r):
        u, ur = self.u(r), self.u_r(r)
        return 2*u*ur*self.w2(r) + u*u*self.r0/self.lam*((1 - u)/r**2 + ur/r)

    def R(self, l, n=14):
        """ℓ(r²=r0²+ℓ²)の点での R(x) の級数。R''=g_r/2 の逐次解。"""
        r = mp.sqrt(self.r0**2 + mpf(l)**2)
        c = [r, mp.sign(l)*mp.sqrt(max(0, self.g(r)))]
        while len(c) < n:
            h = self.g_r(Jet(c[:len(c) - 1]))
            j = len(c)
            c.append(h.c[j - 2]/2/(j*(j - 1)))
        return Jet(c)

    def NR(self, l, n=14):
        R = self.R(l, n)
        return self.u(R), R

    def dxdl(self, l):
        if l == 0:
            return 1/mp.sqrt(self.r0*self.g_r(self.r0)/2)
        r = mp.sqrt(self.r0**2 + l*l)
        return abs(l)/(r*mp.sqrt(self.g(r)))

    def quad(self, f, l):
        """∫_0^x f dx(f は r の関数)。"""
        if l == 0:
            return mpf(0)
        L = abs(mpf(l))
        F = lambda q: f(mp.sqrt(self.r0**2 + q*q))*self.dxdl(q)
        pts = [0] + [p for p in (1, 4, 16, 64, 256, 1024) if p < L] + [L]
        return mp.sign(l)*mp.quad(F, pts, method='gauss-legendre')

    def D(self):
        """喉での D = r0²(R''/R - N''/N)。"""
        t = self.a*self.lam*(2 - self.lam)/self.r0**2
        lam = self.lam
        y = (1 - lam)**2
        s = lam*(2 - lam)*(1 - t)/(2*(1 + 2*t))      # u0 r0 u_r(r0)
        return (y*lam + (1 - lam)*s)/(2*lam)*(1 - s/y)
