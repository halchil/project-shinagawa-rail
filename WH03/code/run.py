"""全計算。各ジョブは独立で、別プロセスで並列に走る。
  python code/run.py            全ジョブ → 独立結果の固定(ハッシュ) → WH-02 との照合
  python code/run.py --job X    一つだけ
"""
import datetime
import hashlib
import json
import pathlib
import subprocess
import sys
import time

import mpmath as mp
import numpy as np

import pathA as PA
import pathB as B
import regular as G

ROOT = pathlib.Path(__file__).resolve().parents[1]
RES = ROOT/"results"
A0, LAM0 = "0.3", "0.4"
f = float


def PN_formula(a, lam):
    r0 = (1 + mp.sqrt(1 - a*lam**3*(2 - lam)**3))/(lam*(2 - lam))
    return 4*r0*(1 - lam)*(1 + 2*a*lam/r0**2), 2*((2 - 2*lam + lam**2) - a*lam**3*(4 - 3*lam)/r0**2), r0


def rstar(bg):
    return mp.findroot(lambda r: bg.Wi(r) - mp.mpf(1)/3, (bg.r0*1.05, bg.r0*1.3), solver="anderson")


def job_derive():
    import derive
    res, chk = derive.main()
    return dict(momenta=res, printed_over_derived=chk)


def job_residual(dps):
    """各方程式の絶対・規格化残差。点:喉近傍、中間、r* の左右、遠方。"""
    mp.mp.dps = dps
    rows = []
    cases = {"even": {}, "even_left": {}, "odd_left": dict(scalar="odd"), "odd_left_flip": dict(scalar="odd", branch=-1),
             "even_left_flip": dict(branch=-1), "printed_F5": dict(f5="printed"),
             "G4+1e-6": dict(perturb={"G4": "1e-6"}), "F5+1e-6": dict(perturb={"F5": "1e-6"})}
    for name, kw in cases.items():
        bg = B.Background(A0, LAM0, **kw)
        rs = rstar(bg)
        ls = lambda r: mp.sqrt(r**2 - bg.r0**2)
        pts = {"l=1e-6": mp.mpf("1e-6"), "l=1e-2": mp.mpf("1e-2"), "l=0.5": mp.mpf("0.5"), "l=1": mp.mpf(1),
               "r*(1-1e-3)": ls(rs*(1 - mp.mpf("1e-3"))), "r*(1+1e-3)": ls(rs*(1 + mp.mpf("1e-3"))), "l=20": mp.mpf(20)}
        if name != "even":
            pts = {q: pts[q] for q in ("l=1e-2", "l=0.5", "l=20")}
        for pn, l in pts.items():
            l = -l if "left" in name else l
            m = B.momenta(bg, l)
            for q in ("N", "A", "R", "phi"):
                rows.append(dict(dps=dps, case=name, point=pn, eq=q, abs=mp.nstr(abs(m["E_"+q]), 4),
                                 rel=mp.nstr(abs(m["E_"+q])/m["scale_"+q], 4) if m["scale_"+q] else "0"))
    return rows


def job_momenta():
    """喉の片側値、その収束、r* での発散、log 発散の係数、パラメータ走査。"""
    mp.mp.dps = 50
    out = dict(limit=[], scan=[], rstar=[])
    for case, kw in (("even+", {}), ("even-", dict(branch=-1)), ("odd+", dict(scalar="odd"))):
        bg = B.Background(A0, LAM0, **kw)
        for l in ("1e-2", "1e-4", "1e-6"):
            for s in (1, -1):
                m = B.momenta(bg, s*mp.mpf(l))
                out["limit"].append(dict(case=case, l=f(s*mp.mpf(l)), **{q: f(m[q]) for q in m if q[:2] in ("P_", "Q_")}))
    for a, lam in (("0.3", "0.4"), ("0.05", "0.2"), ("0.9", "0.5"), ("0.3", "0.8"), ("3", "0.3"), ("1.5", "0.6")):
        bg = B.Background(a, lam)
        m = B.momenta(bg, mp.mpf("1e-8"))
        pn, pr, r0 = PN_formula(mp.mpf(a), mp.mpf(lam))
        out["scan"].append(dict(alpha=f(a), lam=f(lam), r0=f(r0), rstar_over_r0=f(rstar(bg)/r0), P_N=f(m["P_N"]), P_N_formula=f(pn),
                                P_R=f(m["P_R"]), P_R_formula=f(pr), sigma=f(-pn/r0**2), p=f(pr/(2*(1-mp.mpf(lam))*r0))))
    bg = B.Background(A0, LAM0)
    rs = rstar(bg)
    for d in ("1e-2", "1e-3", "1e-4"):
        for s in (1, -1):
            r = rs*(1 + s*mp.mpf(d))
            z = bg.parts(mp.sqrt(r*r - bg.r0**2))
            X = -bg.psi(r)**2/2*bg.Wi(r)
            out["rstar"].append(dict(delta=f(s*mp.mpf(d)), dL_dphi2=f(z["p2"]), L=f(z["L"]), X=f(X)))
    out["rstar_l"] = f(mp.sqrt(rs**2 - bg.r0**2))
    out["rstar_r"] = f(rs)
    # 二次変分の核 |l| ∂²L/∂N'∂R', ∂²L/∂R'^2 → C(l→0)
    keys, fun = B.compiled()
    iL = keys.index("R1")
    C = []
    for l in (mp.mpf("1e-4"), mp.mpf("1e-6")):
        T = bg.taylor(l, 2)
        vals = [T[0][0], T[0][1], T[0][2], T[1][0], T[1][1], T[2][0], T[2][1], T[2][2], T[3][0], T[3][1]]
        r = mp.sqrt(bg.r0**2 + l*l)
        fs = list(bg.tab(-bg.psi(r)/mp.sqrt(2), bg.a, bg.b1))
        def d(i):
            h = mp.mpf("1e-20")
            v2, v1 = list(vals), list(vals)
            v2[i] += h
            v1[i] -= h
            return (fun(*v2, *fs)[iL] - fun(*v1, *fs)[iL])/(2*h)
        C.append(dict(l=f(l), l_d2L_dR1dR1=f(l*d(6)), l_d2L_dN1dR1=f(l*d(1))))
    out["log_kernel"] = C
    return out


def job_pathA(part):
    """対称性を課さない4次元変分。part: comps / seeds / conv / control"""
    mp.mp.dps = 40
    bg = B.Background(A0, LAM0)
    pn, pr, r0 = map(f, PN_formula(bg.a, bg.lam))
    rows = []

    def add(tag, **kw):
        r = PA.first_variation(bg, **kw)
        q = PA.predict(r["throat"], pn, pr, 1 - f(bg.lam), r0)
        rows.append(dict(tag=tag, total=r["total"], junction_prediction=q, abs_integral=r["abs"], diff=r["total"] - q))
    base = dict(nl=14, nt=8, nth=12, nph=8)
    if part == "comps":
        for c in ([(0, 0)], [(2, 2)], [(3, 3)], [(1, 1)], ["phi"], [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)]):
            add(f"comps {c}", seed=1, comps=c, **base)
    if part == "seeds":
        for s in range(2, 7):
            add(f"all, seed {s}", seed=s, **base)
        for L in (.5, .25):
            add(f"all, seed 2, L={L}", seed=2, L=L, **base)
    if part == "conv":
        for nl, nt, nth, nph in ((8, 8, 8, 8), (12, 8, 10, 8), (18, 9, 14, 9)):
            add(f"grid {nl*2}x{nt}x{nth}x{nph}", seed=3, nl=nl, nt=nt, nth=nth, nph=nph)
        for c in (.1, .01, .001):
            add(f"cut |l|<{c}", seed=3, cut=c, **base)
    if part == "control":
        add("off-throat l0=1.0 (derived F5)", seed=4, center=1.0, L=.5, **base)
        add("off-throat l0=1.0 (printed F5)", seed=4, center=1.0, L=.5, f5="printed", **base)
        add("throat (printed F5)", seed=4, f5="printed", **base)
    return rows


def job_regular(kind):
    rows = []
    vs = ("N", "R") if kind == "III" else ("N", "R", "phi", "A")
    for v in vs:
        for t in ("poly-even", "poly-odd", "smooth-even", "smooth-odd"):
            for e in (1e-1, 1e-2, 1e-3, 1e-4, 1e-5):
                x1, _ = G.variation(kind, e, v, t, n=200)
                x2, ab = G.variation(kind, e, v, t, n=400)
                rows.append(dict(kind=kind, var=v, test=t, L=1.0, eps=e, value=x2, quad_change=abs(x2-x1), absint=ab))
    for L in (.3, .6):
        for v in ("N", "R"):
            x1, _ = G.variation(kind, 1e-5, v, "smooth-even", n=200, L=L)
            x2, ab = G.variation(kind, 1e-5, v, "smooth-even", n=400, L=L)
            rows.append(dict(kind=kind, var=v, test="smooth-even", L=L, eps=1e-5, value=x2, quad_change=abs(x2-x1), absint=ab))
    return rows


class OffShell:
    """場の方程式を満たさない任意の場。像の作用と、種の作用への代入を同じ点で比べる。"""

    def __init__(self, a, lam, kind):
        self.bg = B.Background(a, lam)
        self.kind = kind
        self.tab_i, self.tab_s = B.func_table("image"), B.func_table("seed")

    def F(self, i, l):
        z = self.bg.fields(l)[i]
        bump = [mp.sin(l)/7, mp.cos(2*l)/9, mp.sin(3*l)/11, mp.cos(l)/40][i]
        return z*(1 + bump) if i in (0, 3) else z + bump

    def yw(self, l):
        s = self.F(3, l)/self.F(1, l)
        X, k = -s*s/2, mp.sqrt(2)*self.bg.b1
        y = mp.findroot(lambda q: X + q*q - k*q**3, 1/k)
        return y, mp.sqrt(-X)/y

    def parts(self, l):
        keys, fun = B.compiled()
        D = lambda i, n: [c*mp.factorial(j) for j, c in enumerate(mp.taylor(lambda u: self.F(i, u), l, n))]
        N, A, R, p = D(0, 2), D(1, 1), D(2, 2), D(3, 1)
        y, w = self.yw(l)
        if self.kind == "image":
            T = self.tab_i(y, self.bg.a, self.bg.b1)
        else:
            A = [c*mp.factorial(j) for j, c in enumerate(mp.taylor(lambda u: self.F(1, u)*self.yw(u)[1], l, 1))]
            T = self.tab_s(y, self.bg.a, self.bg.b1)
        return dict(zip(keys, fun(*N, *A, *R, *p, *T)))


def job_offshell():
    """像の作用と種の作用への代入:E_N,E_R は一致するが P は一致しない。解の上で差の閉形式も照合。"""
    mp.mp.dps = 40
    rows = []
    for l in ("0.4", "0.7"):
        m = [B.momenta(OffShell(A0, LAM0, k), mp.mpf(l)) for k in ("image", "seed")]
        for q in ("E_N", "E_R"):
            rows.append(dict(l=f(l), q=q, image=f(m[0][q]), seed_substituted=f(m[1][q]), diff=f(abs(m[0][q]-m[1][q]))))
    a, lam = f(A0), f(LAM0)
    pn, pr, r0 = map(f, PN_formula(mp.mpf(A0), mp.mpf(LAM0)))
    b1 = r0/lam
    c0, c1 = -8*a/(3*b1**3), 4*a/b1
    dN, dR = c0*r0**2 + 2*c1, 2*c0*(1-lam)*r0
    return dict(offshell=rows, P_N_image=pn, P_R_image=pr, c0=c0, c1=c1, dP_N=dN, dP_R=dR, P_N_seed=pn-dN, P_R_seed=pr-dR,
                seed_formula_P_N=4*r0*(1-lam) + a/r0*(-8*lam**2 + 8*lam**3/3))


def job_counter():
    """命題4の反例:像の作用に ∇_μ[n^μ(c0+c1 ³R)] を足す。バルク方程式は不変で喉の殻だけ変わる。"""
    a, lam = f(A0), f(LAM0)
    pn, pr, r0 = map(f, PN_formula(mp.mpf(A0), mp.mpf(LAM0)))
    u, b1 = 1 - lam, r0/lam
    c0 = -pr/(2*u*r0)
    c1 = -(pn + c0*r0**2)/2
    rows = []
    for r in (r0*x for x in (.8, .9, 1, 1.1, 1.3)):          # 同じ理論(α,b1,c0,c1)で M を変える。λ=r/b1
        la = r/b1
        S = 1 + 2*a*(1 - (1-la)**2)/r**2
        M = (S*S - 1)*r**3/(8*a)
        PN = 4*r*(1-la)*(1 + 2*a*la/r**2)
        PR = 2*((2 - 2*la + la**2) - a*la**3*(4 - 3*la)/r**2)
        rows.append(dict(M=M, r0=r, lam=la, P_N=PN, P_R=PR, P_N_total=PN + c0*r*r + 2*c1, P_R_total=PR + 2*c0*(1-la)*r))
    # 共変な c0 項を経路 A で直接積分(3階微分の要らない c0 だけ)
    mp.mp.dps = 40
    bg = B.Background(A0, LAM0)
    old = PA.density

    def dens(g, dg, ddg, dp, ddp, fun):
        gi = np.linalg.inv(g)
        es = lambda s, *x: np.einsum(s, *x, optimize=True)
        sq = np.sqrt(-np.linalg.det(g))
        dgi = -es("...am,...mnc,...nb->...abc", gi, dg, gi)
        up = es("...am,...m->...a", gi, dp)
        s2 = es("...a,...a->...", up, dp)
        ds2 = es("...abc,...a,...b->...c", dgi, dp, dp) + 2*es("...a,...ac->...c", up, ddp)
        div = es("...aba,...b->...", dgi, dp) + es("...ab,...ab->...", gi, ddp) + 0.5*es("...mn,...mnc,...c->...", gi, dg, up)
        # 向き:l>0 で φ_l<0 なので外向きは -n
        return old(g, dg, ddg, dp, ddp, fun) - c0*sq*(div/np.sqrt(s2) - es("...a,...a->...", up, ds2)/(2*s2**1.5))
    PA.density = dens
    try:
        chk = []
        for c in ([(0, 0)], [(2, 2), (3, 3)], [(0, 1), (1, 1), (1, 2)]):
            r = PA.first_variation(bg, 5, nl=14, nt=8, nth=12, nph=8, comps=c)
            chk.append(dict(comps=str(c), total=r["total"], prediction=PA.predict(r["throat"], pn + c0*r0**2, pr + 2*c0*u*r0, u, r0)))
    finally:
        PA.density = old
    return dict(c0=c0, c1=c1, masses=rows, pathA_c0_term=chk)


class Eternal(B.Background):
    """2206.11013 の種。α<0。parts を差し替え、B.momenta で E を検査する。"""

    def __init__(self, a, M, al):
        self.a, self.M, self.al = mp.mpf(a), mp.mpf(M), mp.mpf(al)

    def ff(self, r):
        return 1 + r*r/(2*self.al)*(1 - mp.sqrt(1 + 8*self.al*self.M/r**3 + 8*self.al**2/r**4))

    def parts(self, r):
        keys, fun = B.compiled()
        D = lambda g, n: [c*mp.factorial(j) for j, c in enumerate(mp.taylor(g, r, n))]
        N, A = D(lambda x: mp.sqrt(self.ff(x)), 2), D(lambda x: 1/mp.sqrt(self.ff(x)), 1)
        al, X, be = self.al, -self.ff(r)/(2*r*r), -2*self.al/r**2
        T = [-be**2/(2*al) + 12*be*X + 8*al*X**2, 12*be + 16*al*X, 16*al, 8*al*X, 8*al, 0, 1 - be + 4*al*X, 4*al, 0,
             4*al*mp.log(-X), 4*al/X, -4*al/X**2] + [0]*6
        return dict(zip(keys, fun(*N, *A, r, 1, 0, -1/r, 1/r**2, *T)))


def job_eternal():
    mp.mp.dps = 40
    out = []
    for a, M, al in ((.5, 3.0, -1.0), (.3, 5.0, -1.0)):
        m = B.momenta(Eternal(a, M, al), mp.mpf(20))
        F, r0, rs, u = G.eternal(a, M, al)
        d = dict(a=a, M=M, alpha=al, r0=r0, rstar=rs, u=u, seed_rel_E_N=f(abs(m["E_N"])/m["scale_N"]), seed_rel_E_R=f(abs(m["E_R"])/m["scale_R"]), runs=[])
        for e in (1e-3, 1e-4):
            vN = [G.variation("III", e, "N", "poly-even", n=n, F=F)[0] for n in (80, 120)]
            vR = [G.variation("III", e, "R", "poly-even", n=n, F=F)[0] for n in (80, 120)]
            d["runs"].append(dict(eps=e, dS_N=vN[1], dS_R=vR[1], quad_change=max(abs(vN[1]-vN[0]), abs(vR[1]-vR[0]))))
        out.append(d)
    return out


def job_control():
    """対照:一般相対論。平坦、Schwarzschild 同士の薄殻(Israel の既知の値)。縮約作用の生の形を |l| の平滑化で直接積分。"""
    keys, fun = G.npart()
    out = []

    def dS(Ff, var, eps, n=400, L=1.0):
        l, wl = G.nodes(L, eps, n)
        N, A, R = Ff(l, eps)
        z = np.zeros_like(l)
        T = [z]*18
        T[6] = z + 1
        P = dict(zip(keys, fun(*N, *A, *R, z, z, *T)))
        t = G.tests("poly-even", l, L)
        q = (var, var+"1", var+"2")
        return float(np.sum(wl*sum(np.broadcast_to(P[x], l.shape)*y for x, y in zip(q, t))))

    def flat(l, e):
        z = np.zeros_like(l)
        return (z+1, z, z), (z+1, z), (5 + l, z+1, z)

    def shell(a, M):
        def Ff(l, e):
            q = np.sqrt(l*l + e*e)
            r, r1, r2 = a + q - e, l/q, e*e/q**3               # |l| の平滑化(r を座標に)
            h, h1, h2 = 1 - 2*M/r, 2*M/r**2, -4*M/r**3
            u = np.sqrt(h)
            u1, u2 = h1/(2*u), h2/(2*u) - h1**2/(4*u**3)
            return (u, u1*r1, u2*r1**2 + u1*r2), (1/u, -u1*r1/u**2), (r, r1, r2)
        return Ff
    for v in ("N", "R"):
        out.append(dict(case="flat", var=v, eps=0, dS=dS(flat, v, 1e-3), expected=0.0))
    for a, M in ((3.0, 1.0), (10.0, 1.0)):
        u = np.sqrt(1 - 2*M/a)
        # Israel: κσ=-4u/a, κp=2(1-M/a)/(a u)。δS_g = κσ... : dS_N=2a²κσ, dS_R=-4 u a κp
        sig, p = -4*u/a, 2*(1 - M/a)/(a*u)
        for e in (1e-2, 1e-4, 1e-6):
            out.append(dict(case=f"Schwarzschild shell a={a}", var="N", eps=e, dS=dS(shell(a, M), "N", e), expected=2*a*a*sig))
            out.append(dict(case=f"Schwarzschild shell a={a}", var="R", eps=e, dS=dS(shell(a, M), "R", e), expected=-4*u*a*p))
    return out


def job_printed():
    """印刷式と変換則の比(w=sqrt(1-ky)>0 の範囲で約分)。喉での φ の展開係数の照合。"""
    import sympy as sp
    import theory as th
    om = sp.Symbol("omega", positive=True)
    out = {}
    for q, e in th.printed_check().items():
        e = e.subs(th.y, (1 - om**2)/(sp.sqrt(2)*th.b1))
        e = sp.simplify(sp.powdenest(sp.simplify(e), force=True))
        y2 = ((1 - om**2)/(sp.sqrt(2)*th.b1))**2
        out[q] = "y^2 * " + str(sp.simplify(e/y2)) if "F5" in q else str(e)
    mp.mp.dps = 30
    bg = B.Background(A0, LAM0)
    phi_r = bg.psi(bg.r0)/mp.sqrt(bg.h(bg.r0))
    l = mp.mpf("1e-8")
    phi_l = bg.fields(l)[3]
    F0 = 1/bg.fields(l)[1]**2
    printed = bg.lam/(bg.r0*(bg.lam - 1))
    return dict(ratio_rule_over_printed=out, phi1_printed=f(printed), dphi_dr_at_r0=f(phi_r), dphi_dl_at_0=f(phi_l),
                dphi_dl_slope=f(phi_l/l), slope_expected=f(phi_r/bg.r0), F0=f(F0),
                X_if_printed=f(-F0*printed**2/2), X_from_theory=f(-bg.psi(bg.r0)**2/2*bg.Wi(bg.r0)))


JOBS = {"printed": job_printed, "derive": job_derive, "residual40": lambda: job_residual(40), "residual80": lambda: job_residual(80),
        "residual120": lambda: job_residual(120), "momenta": job_momenta, "offshell": job_offshell, "counter": job_counter,
        "eternal": job_eternal, "control": job_control,
        **{f"pathA_{p}": (lambda p=p: job_pathA(p)) for p in ("comps", "seeds", "conv", "control")},
        **{f"regular_{k}": (lambda k=k: job_regular(k)) for k in ("I", "II", "III")}}


def main():
    if "--job" in sys.argv:
        n = sys.argv[sys.argv.index("--job") + 1]
        t = time.time()
        r = JOBS[n]()
        (RES/f"{n}.json").write_text(json.dumps(r, indent=1, ensure_ascii=False), encoding="utf8")
        print(f"{n}: {time.time()-t:.1f} s")
        return
    log = [f"start {datetime.datetime.now().isoformat(timespec='seconds')} python {sys.version.split()[0]}"]
    todo, run, bad = list(JOBS), {}, []
    while todo or run:                                       # 同時 8 本まで
        while todo and len(run) < 8:
            n = todo.pop(0)
            run[n] = subprocess.Popen([sys.executable, "-X", "utf8", __file__, "--job", n], stdout=subprocess.PIPE,
                                      stderr=subprocess.STDOUT, text=True, encoding="utf8")
        for n, p in list(run.items()):
            if p.poll() is not None:
                o = p.stdout.read().strip()
                log.append(o[-1500:])
                print(o[-1500:], flush=True)
                if p.returncode:
                    bad.append(n)
                del run[n]
        time.sleep(.2)
    H = {n: hashlib.sha256((RES/f"{n}.json").read_bytes()).hexdigest() for n in JOBS if (RES/f"{n}.json").exists()}
    fz = RES/"independent_frozen.json"
    if not fz.exists():                                      # 最初の一回だけ。以後の再計算では上書きしない
        fz.write_text(json.dumps(dict(time=log[0][6:], note="WH-02 の code/results を開く前に固定した独立計算", sha256=H), indent=1, ensure_ascii=False), encoding="utf8")
    import compare
    log.append(compare.main())
    import figures
    for g in (figures.fig1, figures.fig2, figures.fig3, figures.fig4):
        g()
    log.append("failed: " + (", ".join(bad) or "none"))
    (RES/"run_log.txt").write_text("\n".join(log) + "\n", encoding="utf8")
    print(log[-1])
    sys.exit(bool(bad))


if __name__ == "__main__":
    main()
