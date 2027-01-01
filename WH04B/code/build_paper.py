"""results/ の数値を原稿に差し込み、本文の主張を照合して PDF を作る。--all で計算と検査から行う。"""
import json
import math
import pathlib
import sys

from build_common import build, check, run_parallel, sci, up

ROOT = pathlib.Path(__file__).resolve().parents[1]
J = lambda n: json.loads((ROOT/f"results/{n}.json").read_text(encoding="utf8"))
LOW = [".3_.4_1_0.1", ".3_.4_3_0.1", ".3_.4_10_0.1", ".05_.2_3_0.1"]


def values():
    th, te, wb, fo, pa, ba, cc, va, co, li, ge = (J(n) for n in ("throat", "tensor", "wh03b", "fold", "param", "background", "candC", "variation", "covariant", "literature_check", "geometry"))
    cd = [J(f"candD_{k}") for k in range(6)]
    lo, el = [J(f"lowfreq_{n}") for n in LOW], J("lowfreq_ellis")
    base = cd[1]
    r = lambda x, n=4: f"{x:.{n}f}"
    mx = {m: {d: max(max(q["res"]) for q in ba[m][d]) for d in ("20", "35", "50")} for m in "CD"}
    fast = lambda q: max(x["Omega2"] for x in q["modes"])
    om = math.sqrt(fast(lo[1]))
    z = lambda x: "$0$" if x == 0 else sci(x)
    nm = {"N": "$N$ の値", "R": "$R$ の値", "R_slope": "$R$ の傾き", "A": "$A$ の値", "phi": r"$\phi$ の値", "phi_slope": r"$\phi$ の傾き", "mix0": "混合1", "mix1": "混合2", "mix2": "混合3"}
    tv = "\n".join(f"{q['model']} & {nm[q['dir']]} & {z(q['central']['0.004'])} & {z(q['central']['0.001'])} & {z(q['richardson'])}\\\\" for q in va["rows"] if q["dir"] in ("N", "R", "R_slope", "A", "phi_slope", "mix0", "mix2"))
    tD = "\n".join(f"{q['l']:g} & {q['b4']:.4f} & {q['B1']:.4f} & {q['cr2'][0]:.3f} & {q['cr2'][1]:.3f} & {q['ca2'][0]:.3f} & {q['ca2'][1]:.3f}\\\\".replace("& -", "& $-$") for q in base["rows"] if q["l"] in (.001, .3, 1, 2, 4, 10, 100, 1000))
    keys = ("DtDt", "DthDth", "G4X_m0m1", "G5X_e3", "F4_m0m2", "F4_m2m2", "F5")
    o = {e: [round(wb["orders"][e][k]["order"]) for k in keys] for e in ("0.0", "0.1")}
    to = "\n".join(f"{n} & " + " & ".join(map(str, o[e])) + r"\\" for e, n in (("0.0", "E1"), ("0.1", r"$N\to N+0.1\ell$")))
    ld = max(max(abs(q["cs2"]/q["cs2_lit"] - 1), abs(q["prod"]/q["prod_lit"] - 1)) for q in li)
    rat = [q["a4_in"]/q["a4_out"] for q in fo["pairs"]]
    allD = [q for d in cd for q in d["rows"] if q["l"]]
    okD = [all(q["ghost_free"] and min(q["cr2"] + q["ca2"]) > 0 for q in d["rows"] if q["l"]) for d in cd]
    npos = sum(q[2] > 0 and q[4] > 3 for q in pa["rows"])
    coarse = max(abs(fast({"modes": q["coarse"]})/fast(q) - 1) for q in lo)
    v = dict(r0=r(wb["r0"]), D=r(pa["D_base"]), rfold=r(fo["r_fold"], 3), lfold=r(fo["l_fold"], 3), Xmin=r(fo["X_min"], 6), foldlo=f"{min(rat):.1f}", foldhi=f"{max(rat):.0f}",
             nparam=str(pa["n"]), npos=str(npos), cr2=f"{1/pa['D_base']:.1f}", ctmax=f"{math.sqrt(1/pa['D_base']):.1f}", lamc=r(pa["lam_c_alpha0"], 3), Q=f"{cc['rows'][0]['Q']:.2f}",
             G2C=r(co[0]["G2"], 3), a4C=r(cc["profile"][0][2], 3), b4C=r(cc["profile"][0][3], 4), npts=str(len(ba["C"]["50"])), resC="、".join(sci(mx["C"][d], 0) for d in ("20", "35", "50")),
             resD="、".join(sci(mx["D"][d], 0) for d in ("20", "35", "50")), asC=f"{cc['far'][1][0]:.2f}", b4far=f"$-{abs(ge['b4_r3_over_rho'][-1]):.3f}M\\rho$", A0D=r(base["rows"][0]["A0"], 3),
             m2PN=f"{wb['m2PN']:.6f}", m2PR=f"{wb['m2PR']:.6f}", tablevar=tv, Rkk=r(ge["rows"][0]["Rkk"], 4), Kre=r(ge["rows"][0]["kretschmann"], 4), Tcross=f"{ge['crossing_time_10M']:.1f}",
             litdiff=up(max(ld, 1e-15)), tableD=tD, nD=str(len(cd)), nDok=str(sum(okD)), caneg=f"{min(min(q['ca2']) for q in cd[3]['rows'] if q['l']):.2f}", ellis=f"{el['modes'][0]['Omega2']:.2f}",
             OmD=r(om, 2), tauD=f"約${1/om:.1f}M$", coarse=f"{math.ceil(coarse*1000)/10:.1f}\\%", tableord=to, supq=f"{wb['sup_quotient']['0.1']:.2f}")
    at = lambda q, l: next(x for x in q if x["l"] == l)
    check({
        "4次元の成分計算と縮約の差は零": all(p[1] == "0" for q in te for p in q.values()),
        "喉の各項": th["G2"]["A"] == "G2_00*N0*r0**2" and th["G4"]["A"] == "2*G4_00*N0" and all(th[t][q] == "0" for t in ("G3", "G5", "F4", "F5") for q in "NAR") and all(th[t]["p"] == "0" for t in ("F4", "F5")),
        "E_R=4N0G4(D-1)/r0": th["compat"] == "-4*G4_00*(-N0*R2*r0 + N0 + N2*r0**2)/r0",
        "D<1": pa["Dmax"] < 1 and pa["F0max"] < 1 and abs(pa["D_base"] - pa["D_closed"]) < 1e-12,
        "黄色の領域がある": pa["disagree"] > 0 and all(not (q[2] <= 0 and q[4] > 3) for q in pa["rows"]),
        "折り返しは一つ": fo["turns"] == 1 and min(rat) > 2,
        "残差は精度とともに減る": all(mx[m]["20"] < 1e-7 and mx[m]["35"] < mx[m]["20"]*1e-10 and mx[m]["50"] < mx[m]["35"]*1e-10 for m in "CD"),
        "C はどこでもゴースト": all(not q["ghost_free"] and q["detK"] < 0 for q in cc["rows"]) and len(cc["rows"]) == 25 and all(q["Q"] > 0 for q in cc["rows"]),
        "C の a4,b4 は正": all(q["a4"] > 0 and q["b4"] > 0 for q in cc["rows"]),
        "遠方のゴースト -Qq/4r²": abs(at(cc["rows"][:5], 100.0)["detK"]/cc["rows"][0]["Q"] + 1) < .05,
        "C の √-X": abs(cc["far"][1][0] + cc["far"][1][1]) < 2e-3 and abs(cc["far"][1][0]/(wb["r0"]/.8 - cc["rows"][0]["Q"]/8) - 1) < 1e-3,
        "F4~|X|^-3/2": abs(math.log10(co[-1]["F4"]/co[-2]["F4"])/math.log10(co[-1]["X"]/co[-2]["X"]) + 1.5) < .01,
        "b4 の r^-3": abs(ge["b4_r3_over_rho"][-1] + 5.5) < 1e-3,
        "有限変形の一次は零": all(abs(q["richardson"]) < 1e-9 for q in va["rows"]) and all(abs(q["central"]["0.001"]) < 1e-4 for q in va["rows"]) and va["fit_error"] < 1e-12,
        "差は s²": all(abs(q["central"]["0.004"]/q["central"]["0.001"] - 16) < .5 for q in va["rows"] if abs(q["central"]["0.001"]) > 1e-7),
        "速さは実数": all(q["im"] < 1e-6 for q in allD), "J の大きさによらない": all(q["dJ"] < 1e-4 for q in allD),
        "D の合否": okD == [True, True, True, False, True, True], "D はゴーストなし": all(q["ghost_free"] for q in allD), "16点": all(len([q for q in d["rows"] if q["l"]]) == 16 for d in cd),
        "動径スカラーは1": all(abs(q["cr2"][0] - 1) < 1e-6 for q in allD), "喉のテンソル": all(abs(at(d["rows"], .001)["cr2"][1]*d["rows"][0]["b4"] - 1) < 1e-4 for d in cd),
        "元の系は喉で正則": all(abs(d["rows"][0]["M"]/d["rows"][1]["M"] - 1) < 1e-3 for d in cd), "B1=0 の点の付近で有界": at(base["rows"], 1.5)["B1"] < 0 < at(base["rows"], 2)["B1"] and max(q["M"] for q in base["rows"] if q["l"] <= 2) < 50,
        "文献の式": ld < 1e-6, "Ellis": len(el["modes"]) == 1 and abs(el["modes"][0]["Omega2"] - 1.39) < .01,
        "D は低周波で不安定": all(len(q["modes"]) >= 2 and q["V_negative"] and q["AB_positive"] for q in lo), "格子": coarse < .02, "積分の設定": all(abs(c/m["Omega2"] - 1) < .03 for q in lo for m in q["modes"] for c in m["check"]),
        "旧作用": abs(wb["m2PN"] + 15.07523752) < 1e-7 and abs(wb["m2PR"] + 5.41706899) < 1e-7 and all(abs(q - wb["m2PN"]) < 1e-10 for q in wb["quotients"]["N"].values()),
        "F5": all(abs(q["y3"]) < 1e-14 and 100 < 1/abs(1 + q["y5"]) < 250 for q in wb["degeneracy"]),
        "次数": o == {"0.0": [2, 2, 1, 3, 1, 1, 1], "0.1": [1, 2, 0, 2, 0, 1, 0]}, "上限は一様": max(wb["sup_quotient"].values()) - min(wb["sup_quotient"].values()) < 1e-6,
        "傾きの差分商は零": all(abs(q) < 1e-13 for q in wb["slope_N"].values()), "収束条件": all(q["Rkk"] < 0 for q in ge["rows"]),
    })
    return v


if __name__ == "__main__":
    if "--all" in sys.argv:
        (ROOT/"results/run_log.txt").write_text("", encoding="utf8")
        run_parallel(ROOT, [["code/quad.py"]])
        run_parallel(ROOT, [["code/lowfreq.py", n] for n in LOW + ["ellis"]] + [["code/checks.py", "throat"], ["code/checks.py", "background"], ["code/checks.py", "candC"]] +
                     [["code/checks.py", "candD", str(k)] for k in range(6)] + [["code/checks.py", j] for j in ("tensor", "wh03b", "fold", "param", "variation", "covariant", "literature", "geometry")], n=6)
        run_parallel(ROOT, [["code/figures.py"], ["-m", "pytest", "-q", "-n", "3"]])
    build(ROOT, values())
