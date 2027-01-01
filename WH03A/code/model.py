"""WH-03A の理論と背景。WH-03 のコードは参照していない。

球対称静的 ds^2=-N^2dt^2+A^2dl^2+R^2dΩ^2、X=-(dφ)^2/2。Xbar=-y^2、k=√2 b1、w=√(1-k y)>0。
縮約作用は共変作用に e_i(∇∇φ) を代入して作る。
"""
import mpmath as mp
import sympy as sp

y, al, k = sp.symbols("y alpha k", positive=True)
w = sp.sqrt(1 - k*y)
Xim = -y**2*(1 - k*y)


def image(p=3):
    """付録 A の関数(b1=k/√2)。p は F5 の分母の y の冪。印刷式は p=5。G3,G5 は X=0 で零になる原始関数。"""
    J = 3*k*y - 2
    return dict(X=Xim, G2=8*al*y**4*w, G3=-32*al/k**2*(w - w**3/3), G4=(1 - 4*al*y**2)*w,
                G5=-8*al*sp.log((1 - w)/(1 + w)), F4=k*(1 - 2*k*y)*(1 + 4*al*y**2)/(4*y**3*J*w**5),
                F5=-al*k*(1 - 2*k*y)/(3*y**p*J*w**7))


def seed():
    return dict(X=-y**2, G2=8*al*y**4, G3=8*al*y**2, G4=1 - 4*al*y**2, G5=-4*al*sp.log(y**2), F4=sp.S(0), F5=sp.S(0))


def lagrangian(th, N, A, R, s, Y, v):
    """L=N A R^2 𝓛。s=φ'/A、Y は y(v)。N,A,R,s は v の関数。"""
    D = lambda f: sp.diff(f, v)/A
    a, b = D(N)/N, D(R)/R
    m = [a*s, D(s), b*s, b*s]                                   # ∇^μ∇_νφ
    e2 = sum(m[i]*m[j] for i in range(4) for j in range(i))
    e3 = sum(m[i]*m[j]*m[n] for i in range(4) for j in range(i) for n in range(j))
    t2, t3 = 2*a*b*s**2 + b**2*s**2, a*b**2*s**3
    ric = -2*(D(D(N))/N + 2*D(D(R))/R + 2*a*b + b**2 - 1/R**2)
    G = [2*D(D(R))/R + b**2 - 1/R**2, 2*a*b + b**2 - 1/R**2, D(D(N))/N + D(D(R))/R + a*b]
    dX = lambda f: sp.diff(f, y)/sp.diff(th["X"], y)
    at = lambda f: f.subs(y, Y)
    return N*A*R**2*(at(th["G2"]) - at(th["G3"])*sum(m) + at(th["G4"])*ric + 2*at(dX(th["G4"]))*e2
                     + at(th["G5"])*(G[0]*m[0] + G[1]*m[1] + 2*G[2]*m[2]) - at(dX(th["G5"]))*e3
                     + 4*at(th["X"]*th["F4"])*t2 + 12*at(th["X"]*th["F5"])*t3)


def euler(L, q, v):
    q1, q2 = sp.diff(q, v), sp.diff(q, v, 2)
    return sp.diff(L, q) - sp.diff(sp.diff(L, q1), v) + sp.diff(sp.diff(L, q2), v, 2)


# ---- 背景(多倍長)----
class BG:
    def __init__(self, a, lam, root=1):
        self.a, self.lam = mp.mpf(a), mp.mpf(lam)
        c = self.lam*(2 - self.lam)
        self.r0 = (1 + root*mp.sqrt(1 - self.a*c**3))/c          # M=1
        self.b1 = self.r0/self.lam
        self.k = mp.sqrt(2)*self.b1

    def S(self, r):
        return mp.sqrt(1 + 8*self.a/r**3)

    def u(self, r):
        return mp.sqrt(1 + r*r/(2*self.a)*(1 - self.S(r))) if self.a else mp.sqrt(1 - 2/r)

    def ru_r(self, r):
        """r u_r = (1-u^2)(3-S)/(4uS)"""
        u, S = self.u(r), self.S(r)
        return (1 - u*u)*(3 - S)/(4*u*S)

    def phi_r(self, r):
        u = self.u(r)
        return (u - 1)/(r*u)

    def wi(self, r):
        return 1 - self.b1*(1 - self.u(r))/r

    def E2N(self, l):
        """本文の閉形式:E2 の左側 (l<0) の N 方程式"""
        l = abs(l)
        r = mp.sqrt(self.r0**2 + l*l)
        u, S = self.u(r), self.S(r)
        return 16*self.a*l*(1 - u)**2*(3*(1 + u) - (1 - u)*S)/(r**3*S)
