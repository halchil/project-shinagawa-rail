"""背景を保つ理論の候補。係数は φ 一定面の分解 L=√-h 𝒩[a2+a4(K²-K_ijK^ij)+b4 ³R] で表す。

C  :シフト対称(a2,a4,b4 は X だけの関数)、φ は喉で単調(φ'=s(R)=1/(R²+b))、スカラー流束 Q=N R² F_s は定数。
D  :φ と X の関数。背景で a4=1。b4 は異方性の方程式から決まり、X についての傾きを安定性の条件で選ぶ。
返り値は x の級数:p0=a4, G=-∂_𝒩(a4/𝒩), p2, b4, B1=∂_𝒩(𝒩b4), B2, A0=a2, A1, A2。
"""
from bg import Geo, Jet, mp, mpf


def tadpoles(N, R, a4, b4, G, B1):
    k, kt = R.d()/R, N.d()/N
    Q = 2*k*kt + k*k
    A0 = -(2*b4 + 2*a4*R.d()*R.d() - 4*(a4*R*R.d()).d())/(R*R)          # E_N=0
    A1 = 2*G*Q - 2*B1/(R*R)                                             # E_A=0(ラプス 𝒩 の一次)
    return A0, A1


class C:
    def __init__(self, geo, b=0):
        self.g, self.b = geo, mpf(str(b))
        g = geo
        self.s = lambda r: 1/(r*r + self.b)
        self.I = lambda l: g.quad(lambda r: self.s(r)/(1 - 4/(r*(1 + g.S(r))))/r, l)
        self.Q = 4/self.I_inf()                                        # a4(∞)=1

    def I_inf(self):
        g = self.g
        F = lambda q: self.s(mp.sqrt(g.r0**2 + q*q))/g.u(mp.sqrt(g.r0**2 + q*q))**2/mp.sqrt(g.r0**2 + q*q)*g.dxdl(q)
        return mp.quad(F, [0, 1, 4, 16, 64], method='gauss-legendre') + mp.quad(lambda t: F(1/t)/t**2, [0, mpf(1)/64], method='gauss-legendre')

    def jets(self, l, n=16):
        g = self.g
        N, R = g.NR(l, n)
        s = 1/(R*R + self.b)
        I = (s/(N*N*R)).integ(self.I(l))
        a4 = self.Q/4*N*I/R.d()
        k, kt = R.d()/R, N.d()/N
        q = 2*k*kt + k*k
        iv = 1/(N*R*R)
        b4 = R**3*(self.Q*s*(N.d()/(N*N*R*R) + 2*R.d()/(N*R**3)) - 4*a4.d()*q - 2*a4*q.d())/(4*R.d())
        a2 = 2*a4*q - 2*b4/(R*R) + self.Q*s*iv
        return dict(N=N, R=R, s=s, a4=a4, b4=b4, a2=a2)

    def coeff(self, l, n=16):
        """𝒩 による微分は s_eff=s/𝒩 による微分に直す。f_s=f'/s'(喉では約分される)。"""
        j = self.jets(l, n)
        s, a4, b4, a2 = (j[q] for q in ('s', 'a4', 'b4', 'a2'))
        ds = lambda f: f.d()/s.d()
        d1 = lambda f: -(s*ds(f))                                       # ∂_𝒩 f
        d2 = lambda f: 2*s*ds(f) + s*s*ds(ds(f))                        # ∂²_𝒩 f
        out = dict(N=j['N'], R=j['R'], p0=a4, G=a4 - d1(a4), p2=d2(a4) - 2*d1(a4) + 2*a4,
                   b4=b4, B1=b4 + d1(b4), B2=2*d1(b4) + d2(b4), A0=a2, A1=a2 + d1(a2), A2=2*d1(a2) + d2(a2))
        return out


class DD:
    """a4=1(背景)。W=N R²(k-kt), b4=W'/N、Γ=a4、N B1/k = W+f、f=c·atan(W/L)-m/W。
    f'>0 がゴーストのない条件。c=6M/π は遠方で B1-1=O(r⁻²) となる値。m>0 で喉の B1 が負になり、
    喉での拘束の零点 Γk=0 が正則になる。Σ はスカラーの動径の速さが1になる値。"""
    def __init__(self, geo, L=3, m=1, c=None):
        self.g, self.c, self.L, self.m = geo, 6/mp.pi if c is None else mpf(str(c)), mpf(str(L)), mpf(str(m))

    def coeff(self, l, n=16):
        N, R = self.g.NR(l, n)
        k, kt = R.d()/R, N.d()/N
        one = Jet([1] + [0]*(n - 1))
        W = N*R*R*(k - kt)
        b4 = W.d()/N
        fx = (self.c*(W/self.L).atan()).d() + self.m*W.d()/(W*W) if l else None
        if l:
            B1 = k*(W + self.c*(W/self.L).atan())/N - self.m*(k/W)/N
            kf = k*k*fx
        else:                                                           # 喉:k/W を約分してから計算
            kW = k/W
            B1 = k*(W + self.c*(W/self.L).atan())/N - self.m*kW/N
            kf = k*k*(self.c*(W/self.L).atan()).d() + self.m*kW*kW*W.d()
        G = one
        A0, A1 = tadpoles(N, R, one, b4, G, B1)
        zero = one*0
        # c_s²(スカラー, 動径)=1 となる Σ:4a4(1+2kt/k)-Σa4²/(Γk)² = 2(Y'-W')/N
        Sig = 4*k*k + 8*k*kt - 4*kf/N
        q = 2*k*kt + k*k
        return dict(N=N, R=R, p0=one, G=G, p2=zero, b4=b4, B1=B1, B2=zero, A0=A0, A1=A1, A2=Sig, q=q)


def ellis(l, r0=1, n=16):
    """検査用:GR+ファントム(Ellis)。"""
    x = Jet([l, 1] + [0]*(n - 2))
    R = (x*x + r0*r0).sqrt()
    N = Jet([1] + [0]*(n - 1))
    A0 = r0*r0/(R**4)               # -K X の符号が逆の運動項:a2=+s²/2 → 2 r0²/R⁴·…は E_N で決める
    A0, A1 = tadpoles(N, R, N, N, N, N)
    return dict(N=N, R=R, p0=N, G=N, p2=2*N, b4=N, B1=N, B2=0*N, A0=A0, A1=A1, A2=2*A0)
