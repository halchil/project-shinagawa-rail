"""α=0 の E2:N だけを変えた作用差が E1 と同じで、-8 r0(1-λ)s η(0) になることの確認。
使い方: WH03B/.venv/Scripts/python -X utf8 WH03_integrated/e2_alpha0.py   (WH03B の二階作用 L2 を使う)"""
import json, pathlib, sys
import mpmath as mp
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent/"WH03B"/"code"))
import core
mp.mp.dps = 30


class BG0(core.BG):                      # α=0: r0=2/[λ(2-λ)]、u=√(1-2/r)
    def __init__(self, lam):
        self.lam = mp.mpf(lam); self.r0 = 2/(self.lam*(2 - self.lam)); self.b1 = self.r0/self.lam
        self.k = mp.sqrt(2)*self.b1

    def u(self, r):
        return mp.sqrt(1 - 2/r)


def eta(l, L):                           # (1-(l/L)²)^4 とその微分
    z = l/L; q = 1 - z*z
    return q**4, -8*z*q**3/L, (-8*q**3 + 48*z*z*q*q)/L**2


out = []
for lam in ("0.2", "0.4", "0.7"):
    bg = BG0(lam); L = mp.mpf("0.5"); s = mp.mpf("0.05")
    def diff(l, sg):                     # sg=-1: E2(左側で φ の符号を反転)
        N, A, R, P = bg.jet(l)
        g = sg if l < 0 else 1
        f = lambda e: core.L2(N[0] + e*eta(l, L)[0], N[1] + e*eta(l, L)[1], N[2] + e*eta(l, L)[2], A[0], A[1],
                              R[0], R[1], R[2], g*P[0], g*P[1], mp.mpf(0), bg.k, lib=mp)
        return f(s) - f(0)
    pts = [-L, -L/2, -mp.mpf("1e-6"), mp.mpf("1e-6"), L/2, L]
    val = {n: sum(mp.quad(lambda l: diff(l, g), pts[i:i + 2], maxdegree=4) for i in (0, 1, 3, 4)) for n, g in (("E1", 1), ("E2", -1))}
    pred = -8*bg.r0*(1 - bg.lam)*s
    out.append(dict(lam=lam, E1=mp.nstr(val["E1"], 12), E2=mp.nstr(val["E2"], 12), pred=mp.nstr(pred, 12), rel=float(abs(val["E2"]/pred - 1))))
    print(out[-1], flush=True)
(HERE/"e2_alpha0.json").write_text(json.dumps(out, indent=1, ensure_ascii=False), encoding="utf8")
assert all(o["rel"] < 1e-5 for o in out)
