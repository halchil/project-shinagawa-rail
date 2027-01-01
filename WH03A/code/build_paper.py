"""results/ の数値を原稿に差し込み、本文の主張を照合して PDF を作る。--all で計算と検査から行う。"""
import csv
import json
import pathlib
import sys

from build_common import build, check, run_parallel, sci, up

ROOT = pathlib.Path(__file__).resolve().parents[1]
J = lambda n: json.loads((ROOT/f"results/{n}.json").read_text(encoding="utf8"))
CSV = lambda n: list(csv.DictReader(open(ROOT/f"results/{n}.csv", encoding="utf8")))


def values():
    d, m, f5, l4 = J("derive"), J("misc"), J("fig5"), J("local4d")
    res = {n: CSV(f"residual_dps{n}") for n in (30, 60, 90)}
    g = lambda c, q, n=90, l=None: float(next(r for r in res[n] if r["alpha"] == "0.3" and r["lam"] == "0.4" and r["case"] == c and r["eq"] == q
                                              and abs(float(r["l"])) == (l or .5))["residual"])
    ok = {n: max(float(r["rel"]) for r in res[n] if r["case"] in ("right", "E1_left")) for n in res}
    e2 = [r for r in res[90] if r["closed_form"]]
    agree = max(abs(float(r["residual"])/float(r["closed_form"]) - 1) for r in e2)
    z = lambda x: "$0$" if abs(x) < 1e-30 else f"${x:.5f}$"
    lab = [("right", "右側の解"), ("E1_left", "E1 左"), ("E2_left", "E2 左"), ("right_printed", "右側、$F_5$ 印刷式"), ("E2_left_printed", "E2 左、$F_5$ 印刷式")]
    tab = "\n".join(n + " & " + " & ".join(z(g(c, q)) for q in ("N", "A", "R", "phi")) + r"\\" for c, n in lab)
    q = lambda x: "$0$" if x == 0 else f"${x:.9f}$" if abs(x) > 1e-7 else sci(x)
    t4 = "\n".join(f"({r['alpha']}, {r['lam']}) & {r['ext']}、$y^{r['p']}$ & {r['center']} & {q(r['total'])} & {q(r['predicted']) if r['p'] == 3 else '---'} & {r['size']:.1f}\\\\" for r in l4)
    mi = m["minus_root"]
    e24 = [r for r in l4 if r["ext"] == "E2" and r["p"] == 3]
    v = dict(r0=f"{m['r0']:.4f}", c2=f"{m['phi_series'][0]:.5f}", c4=f"{m['phi_series'][1]:.6f}", xdiff=up(max(max(x["diff"] for x in m["X"]), 1e-40)) + " 以下",
             mX0=f"{m['printed_mX0']:.5f}", mXmax=f"{m['mX_max']:.5f}", figA=f"{f5[0]['fig_at_0']:.3f}", figB=f"{f5[3]['fig_at_0']:.3f}",
             figdev=f"{100*max(r['max_rel_dev_dphidr'] for r in f5[:4]):.0f}\\%", figdev5=f"{100*f5[4]['max_rel_dev_dphidr']:.0f}\\%",
             prR=f"{g('right_printed', 'N'):.3f}", prL=f"{g('E2_left_printed', 'N'):.3f}", prsum=f"{g('right_printed', 'N') + g('E2_left_printed', 'N'):.6f}",
             base=f"{g('E2_left', 'N'):.6f}", mina=f"{mi['alpha']:.3f}", minr=f"{mi['r0']:.3f}", minz=f"{mi['zero_r']:.3f}", table=tab, table4=t4,
             agree="相対 " + up(max(agree, 1e-15)), npar=str(len({(r["alpha"], r["lam"]) for r in e2})), r30=sci(ok[30]), r60=sci(ok[60]), r90=sci(ok[90]))
    check({
        "E_N の恒等式": d["offshell_identity_EN_image_minus_seed"] == "0",
        "右側は解": d["right_onshell"] == "0", "閉形式": d["left_onshell_minus_closed_form"] == "0", "r h_r": d["check_r_h_r"] == "0",
        "保存流": d["current"] == "0" and d["other_root_current"] == "0" and d["current_left"] == "-8*alpha*(u - 1)**2*(5*S*u + S - 3*u - 3)/(S*r**3)",
        "F5": d["F5_degeneracy_over_y3"] == "1" and d["F5_degeneracy_over_printed"] == "y**2", "B.4": d["F0_minus_B4"] == "0",
        "F0 は t で減少、端は (1-λ)/2": d["F0_over_1ml_dt"] == "3*(lambda - 2)/(4*(2*t + 1)**2)" and d["F0_over_1ml_t0_t1"][1] == "-(lambda - 1)/2",
        "φ1 は dφ/dr": abs(m["phi1"] - m["phi1_formula"]) < 1e-14, "級数": m["phi_series_err"][-1][1] < m["phi_series_err"][0][1]/3000,
        "一次項は定義域の外": m["printed_mX0"] > m["mX_max"] and m["dom_scan"] > 27/8,
        "図5は dφ/dl でない": all(r["max_abs_dev_dphidl"] > 5*r["max_abs_dev_dphidr"] for r in f5) and all(r["fig5a_oddness"] < 1e-3 for r in f5),
        "図5のずれは4-12%": .03 < min(r["max_rel_dev_dphidr"] for r in f5) and max(r["max_rel_dev_dphidr"] for r in f5[:4]) < .125,
        "5番目の曲線は許容域外": f5[4]["S0"] > 3,
        "E1 は精度で減る": ok[90] < ok[60]*1e-10 < ok[30]*1e-20, "E2 は桁数によらない": g("E2_left", "N", 30) == g("E2_left", "N", 90),
        "E2 は閉形式と一致": agree < 1e-13, "E2 は全点で正": all(float(r["residual"]) > 0 for r in e2),
        "印刷式の和": abs(g("right_printed", "N") + g("E2_left_printed", "N") - g("E2_left", "N")) < 1e-12,
        "括弧の下限": m["bracket_over_6u_min"] >= 1 - 1e-12,
        "小さい根": mi["bracket_r0"] < 0 < mi["bracket_2r0"] and mi["h_min"] > 0 and mi["wi_min"] > 0 and abs(float(mi["other_eq_at_zero"]["N"])) < 1e-20
                  and min(abs(float(mi["other_eq_at_zero"][k])) for k in ("R", "phi")) > .1,
        "喉の運動量の閉形式": all(abs(r["P_N"] - r["P_N_closed"]) + abs(r["P_R"] - r["P_R_closed"]) + abs(r["P_phi"]*(r["side"] != "E2")) + abs(r["P_A"]) < 1e-6 for r in J("throat")),
        "4次元の一致": all(abs(r["total"]/r["predicted"] - 1) < 1e-8 for r in e24),
        "4次元 E1 は零": all(abs(r["total"]) < 1e-12 for r in l4 if r["ext"] == "E1" and r["p"] == 3),
        "4次元 印刷式の右は非零": all(abs(r["total"]) > .1 for r in l4 if r["p"] == 5),
    })
    return v


if __name__ == "__main__":
    if "--all" in sys.argv:
        (ROOT/"results/run_log.txt").write_text("", encoding="utf8")
        run_parallel(ROOT, [["code/derive.py"], ["code/local4d.py"], ["code/numeric.py", "30"], ["code/numeric.py", "60"], ["code/numeric.py", "90"],
                            ["code/numeric.py", "misc"], ["code/numeric.py", "throat"], ["code/fig5.py"], ["-m", "pytest", "-q", "-n", "4"]])
        run_parallel(ROOT, [["code/figures.py"]])
    build(ROOT, values())
