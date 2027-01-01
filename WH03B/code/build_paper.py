"""results/ の数値を原稿に差し込み、本文の主張を照合して PDF を作る。--all で計算と検査から行う。"""
import json
import math
import pathlib
import sys

from build_common import build, check, run_parallel, sci, up

ROOT = pathlib.Path(__file__).resolve().parents[1]
J = lambda n: json.loads((ROOT/f"results/{n}.json").read_text(encoding="utf8"))


def values():
    la, di, lg, mv, cu, li, co = (J(n) for n in ("lapse", "directions", "logdiv", "moved", "curve", "limits", "controls"))
    fd, ad, asp = [r for s in (1, 2, 3) for r in J(f"finite4d_{s}")], J("adm_check_0") + J("adm_check_1"), J("aspherical")
    ll = J("first_order")
    z = lambda x: "$0$" if x == 0 else f"${x:.6f}$" if abs(x) > 1e-6 else sci(x)
    names = {"N 値": "$N$ の値", "N 傾き": "$N$ の傾き", "R 値(傾き0)": "$R$ の値(傾き0)", "R 曲率": "$R$ の曲率", "A 値": "$A$ の値",
             "φ 値(傾き0)": r"$\phi$ の値(傾き0)", "φ 曲率": r"$\phi$ の曲率", "N,A,R,φ 混合": "混合"}
    td = "\n".join(f"{names[r['name']]} & {z(r['plus']['0.001'])} & {z(r['minus']['-0.001'])} & {z(r['formal'])} & {z(r['predicted'])}\\\\" for r in di["rows"] if r["name"] in names)
    t4 = "\n".join(f"({r['alpha']}, {r['lam']})、{r['seed']} & {r['plus']:.5f} & {r['minus']:.5f} & {r['mean']:.6f} & {r['predicted']:.6f} & {sci(r['mean'] - r['predicted'])}\\\\".replace("(.", "(0.").replace(", .", ", 0.")
                   for r in fd if r["s"] == 1e-3).replace("& -", "& $-$")
    m2 = next(r for r in mv if r["s"] == 2e-3)
    asym = (m2["coef_x2"][0][0] - m2["coef_x2"][0][1])/2
    T = lambda reg, s, e: next(r for r in li["table"] if (r["reg"], r["s"], r["eps"]) == (reg, s, e))["value"]
    per = T("I", .1, 1e-5) - T("I", .1, 1e-4)
    cp, cm = (next(r for r in cu["rows"] if r["s"] == s) for s in (2e-3, -2e-3))
    r0, lam = 3.0623020702746078, .4
    logrel = max(abs(r["per_log"][-1]/r["predicted"] - 1) for r in lg)
    a0 = [r for r in asp if r["alpha"] == ".3" and r["rho"] == 1e-3]
    v = dict(lstar="2.03", l1l2=up(ll["diff"]), lapseN=str(len(la["rows"])), lapsemax=up(max(abs(r["diff"]) for r in la["rows"])), lapsemp=sci(float(la["precision"][-1]["diff"])),
             lapseval=f"{la['rows'][0]['quotient']:.6f}", twoC=f"{li['twoC']:.4f}", logmax=up(max(logrel, 1e-15)),
             mvpred=sci(m2["predicted"], 3).strip("$"), mvnum=sci(asym, 3).strip("$"), naive="、".join(f"$\\rho={x['rho_over_lc']:g}|\\ell_c|$ で {x['value']:.2f}" for x in m2["naive"][:2]),
             curvec=f"{cp['Rprime_over_s2']:.3f}", curvep=f"{cp['D_curve']:.4f}", curvem=f"{cm['D_curve']:.4f}", curvepred=f"{cp['predicted']:.4f}",
             tabledir=td, sig=f"{-li['PN']/r0**2:.3f}", p=f"{li['PR']/(2*(1 - lam)*r0):.3f}", table4=t4, asn=f"{a0[0]['rho3_mean']:.3f}", asp=f"{a0[0]['predicted']:.3f}",
             slope=f"{li['slope']:g}", Iform=f"{li['I_formal']:.5f}", perdec=f"{per:.3f}", perdecp=f"{.1*li['twoC']*li['slope']**2*math.log(10):.3f}",
             III=f"{li['III'][-1]['value']:.4f}", m2PN=f"{-2*li['PN']:.4f}", flux=f"{co['flux_classical']:.6f}", fluxp=f"{co['flux_expected']:.6f}")
    D = {r["name"]: r for r in di["rows"]}
    quad = [(a, b) for a in fd for b in fd if a["s"] == 1e-2 and b["s"] == 1e-3 and (a["alpha"], a["seed"]) == (b["alpha"], b["seed"])]
    De = lambda reg, q, e: next(r for r in li["D_eps"] if (r["reg"], r["var"], r["eps"]) == (reg, q, e))["value"]
    check({
        "N の作用差は振幅によらない": max(abs(r["diff"]) for r in la["rows"]) < 1e-11,
        "多倍長": abs(float(la["precision"][-1]["diff"])) < 1e-11 and all(abs(float(a["diff"])) >= abs(float(b["diff"]))*.99 for a, b in zip(la["precision"], la["precision"][1:])),
        "D=I=予測(許容方向)": all(abs(r["D"] - r["predicted"]) < 1e-3 and abs(r["formal"] - r["predicted"]) < 1e-10 for r in di["rows"]),
        "s とともに収束": all(abs(r["plus"]["0.0001"] - r["predicted"]) < .02*abs(r["plus"]["0.01"] - r["predicted"]) + 1e-9 for r in di["rows"]),
        "喉の外の対照は零": all(abs(r["D"]) < 1e-5 for r in di["off_throat"]),
        "対数の係数": logrel < 1e-9, "発散は正で両符号": all(r["per_log"][-1] > 0 for r in lg) and len({r["s"] > 0 for r in lg}) == 2,
        "2C は 4.57": abs(li["twoC"] - 4.57) < .005,
        "動いた零点の係数": all(abs((r["coef_x2"][0][0] - r["coef_x2"][0][1])/2/r["predicted"] - 1) < .02 for r in mv),
        "切り取りは発散を見落とす": all(abs(r["naive"][0]["value"]) < 1 < abs(r["naive"][-1]["value"]) for r in mv),
        "曲線は有限で予測へ": abs((cp["D_curve"] + cm["D_curve"])/2 - cp["predicted"]) < 1e-5, "直線は s^2 で残る": all(abs(r["Rprime_over_s2"] - .6) < .001 for r in cu["rows"]),
        "引き戻した配位の作用": abs(cu["pulled_back_quotient"] - cu["rows"][0]["D_curve"]) < 1e-6,
        "4次元の一致": all(abs(r["mean"] - r["predicted"]) < 3e-5 for r in fd if r["s"] == 1e-3), "4次元の差は s^2": all(50 < abs((a["mean"] - a["predicted"])/(b["mean"] - b["predicted"])) < 200 for a, b in quad),
        "4次元で X<0": all(r["X_max"] < 0 for r in fd),
        "ADM 形": all(abs(ad[i + 1]["diff"]) < abs(ad[i]["diff"])/10 and abs(ad[i + 1]["diff"]) < 3e-5 for i in (0, 2)),
        "1/ρ^3": all(abs(r["rho3_mean"]/r["predicted"] - 1) < 1e-5 for r in asp) and all(r["predicted"] > 0 for r in asp),
        "I, II は許容方向で D へ": all(abs(De(g, "N", 1e-5) + 2*li["PN"]) < 1e-5 and abs(De(g, "R", 1e-5) + 2*li["PR"]) < 1e-5 and abs(De(g, "phi", 1e-5)) < 1e-5 and abs(De(g, "A", 1e-5)) < 1e-6 for g in ("I", "II")),
        "s→0 が先なら I": all(abs(T(g, 0, 1e-5) - li["I_formal"]) < 1e-5 for g in ("I", "II")),
        "s 固定なら増え続ける": all(abs((T(g, s, 1e-5) - T(g, s, 1e-4))/(s*li["twoC"]*li["slope"]**2*math.log(10)) - 1) < .01 for g in ("I", "II") for s in (.1, .01)),
        "III は別の値": abs(li["III"][-1]["value"] - li["III_predicted"]) < 1e-5 and abs(li["III_predicted"] + 2*li["PN"]) > .5,
        "交換できない積分": all(abs(r["quotient"] - r["exact"]) < 1e-9 for r in co["noncommuting"]),
        "流束": abs(co["flux_classical"] - co["flux_expected"]) < 1e-8, "σ<0<p": li["PN"] > 0 and li["PR"] > 0, "一階形": ll["diff"] < 1e-9,
    })
    return v


if __name__ == "__main__":
    if "--all" in sys.argv:
        (ROOT/"results/run_log.txt").write_text("", encoding="utf8")
        run_parallel(ROOT, [["code/fourd.py", j] for j in ("f1", "f2", "f3", "aspherical", "a0", "a1")] +
                     [["code/oned.py", j] for j in ("lapse", "directions", "logdiv", "moved", "curve", "limits", "controls", "first")] + [["-m", "pytest", "-q", "-n", "4"]], n=6)
        run_parallel(ROOT, [["code/figures.py"]])
    build(ROOT, values())
