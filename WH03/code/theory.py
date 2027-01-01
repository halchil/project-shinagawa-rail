"""理論の定義(経路A・Bで共有する唯一の入力)。

符号 (-,+,+,+)、X=-(∂φ)^2/2、S = (1/2κ)∫√-g L。M=1 の単位で使う。
共有するのは「理論関数の定義」と「背景の式」だけで、作用の評価と変分は各経路で別に実装する。
WH-02 のコードは参照していない。
"""
import sympy as sp

y, al, b1 = sp.symbols("y alpha b1", positive=True)
k = sp.sqrt(2) * b1
w = sp.sqrt(1 - k * y)                      # w = sqrt(W^{-1}) >0(正の枝)
Xy = -y**2 * (1 - k * y)                    # X(y)。像の X = Xbar W^{-1}, Xbar=-y^2


def seed_functions():
    """種(Lu-Pang / 4DEGB)の G2..G5 を y の関数で。Xbar=-y^2"""
    Xb = -y**2
    return dict(G2=8*al*Xb**2, G3=-8*al*Xb, G4=1 + 4*al*Xb, G5=-4*al*sp.log(y**2),
                F4=sp.Integer(0), F5=sp.Integer(0), X=Xb)


def image_functions(f5="derived"):
    """変換後の理論。G3,G5 は印刷された G3X, G5X を積分したもの(定数は全微分なので 0 とする)。
    f5='printed' は付録Aの印刷式(分母 y^5)、'derived' は変換則から導いた y^3。"""
    p = {"printed": 5, "derived": 3}[f5]
    s2 = sp.sqrt(2)
    G5 = -8*al*sp.log((1 - w)/(1 + w))
    G3 = -32*al/k**2*(w - w**3/3)
    F4 = b1*(1 - 2*k*y)*(4*al*y**2 + 1)/(2*s2*y**3*(3*k*y - 2)*w**5)
    F5 = -s2*al*b1*(1 - 2*k*y)/(3*y**p*(3*k*y - 2)*w**7)
    return dict(G2=8*al*y**4*w, G3=G3, G4=(1 - 4*al*y**2)*w, G5=G5, F4=F4, F5=F5, X=Xy)


def printed_check():
    """印刷された G3X, G5X, F4, F5 を変換則 (2.19)-(2.24) と縮退条件から独立に導き、差を返す。"""
    s2 = sp.sqrt(2)
    Xb = sp.Symbol("Xb", negative=True)
    yb = sp.sqrt(-Xb)
    Wi = 1 - b1*sp.sqrt(2)*yb                # W^{-1}=1-b1 sqrt(-2Xb)
    D = (1/Wi - 1)/(2*Xb)                    # W=1+2 D Xb
    W = 1/Wi
    DX = sp.diff(D, Xb)
    J = 1 - 2*Xb**2*DX
    G4b, G5bX, G3bX = 1 + 4*al*Xb, -4*al/Xb, sp.Integer(-8)*al
    # 変換則は (1+2XbD)=W の冪で書かれている
    rule = dict(G4=G4b/W**sp.Rational(1, 2), G5X=G5bX*W**sp.Rational(5, 2)/J,
                F4=(G4b - 2*Xb*sp.diff(G4b, Xb))*DX*W**sp.Rational(5, 2)/(2*J),
                F5=Xb*G5bX*DX*W**sp.Rational(7, 2)/(6*J), G2=8*al*Xb**2/W**sp.Rational(1, 2),
                G3X=G3bX*W**sp.Rational(5, 2)/J)
    rule = {q: sp.simplify(v.subs(Xb, -y**2)) for q, v in rule.items()}
    pr = dict(G4=(1 - 4*al*y**2)*w, G5X=-8*al/(y**2*(3*k*y - 2)*w),
              F4=b1*(1 - 2*k*y)*(4*al*y**2 + 1)/(2*s2*y**3*(3*k*y - 2)*w**5),
              F5=-s2*al*b1*(1 - 2*k*y)/(3*y**5*(3*k*y - 2)*w**7),
              G2=8*al*y**4*w, G3X=16*al/((3*k*y - 2)*w))
    ratio = {q: sp.simplify(rule[q]/pr[q]) for q in rule}
    # 縮退条件 X G5X F4 = 3 F5 (G4 - 2 X G4X) から F5 を解く(変換則の F5 を使わない)
    G4X = sp.diff(pr["G4"], y)/sp.diff(Xy, y)
    F5deg = sp.simplify(Xy*pr["G5X"]*pr["F4"]/(3*(pr["G4"] - 2*Xy*G4X)))
    ratio["F5_degeneracy"] = sp.simplify(F5deg/pr["F5"])
    im = image_functions()
    ratio["G3_integral"] = sp.simplify(sp.diff(im["G3"], y)/sp.diff(Xy, y)/pr["G3X"])
    ratio["G5_integral"] = sp.simplify(sp.diff(im["G5"], y)/sp.diff(Xy, y)/pr["G5X"])
    return ratio


# ---- 背景 ----
def h_of_r(r, a, M=1):
    return 1 + r**2/(2*a)*(1 - sp.sqrt(1 + 8*a*M/r**3))


def r0_of(a, lam, M=1):
    return (M + sp.sqrt(M**2 - a*lam**3*(2 - lam)**3))/(lam*(2 - lam))
