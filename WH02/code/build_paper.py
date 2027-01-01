"""paper_ja.tmpl.tex に計算結果を差し込み、paper_ja.tex と PDF を作る。本文の定性的な主張も結果と照合する。"""
import csv
import re
import shutil
import subprocess
import sys

import numpy as np
from common import D_LY, LY, RES, ROOT, load


def sci(x, n=2):
    m, e = f"{x:.{n - 1}e}".split("e")
    return rf"{m}\times10^{{{int(e)}}}"


def values():
    A, S, B, C, K, X = (load(k) for k in ("A", "A_sim", "B", "C", "C2", "cmp"))
    rows = []
    for r in csv.DictReader(open(RES / "A_speed.csv", encoding="utf-8")):
        y = float(r["y"])
        lab = "$1/6-10^{-3}$" if abs(y - 1 / 6 + 1e-3) < 1e-9 else "$1/6+10^{-3}$" if abs(y - 1 / 6 - 1e-3) < 1e-9 else f"${y:g}$"
        sp = [f"{float(r['c_s/c']):.3f}", f"{float(r['t_10ly_yr']):.3f}"] if r["c_s/c"] else ["---", r["判定"].split(":")[-1].split("(")[0]]
        if y >= 0:
            rows.append(" & ".join([lab, f"${float(r['K']):.3f}$", f"${float(r['G']):.3f}$"] + sp) + r"\\")
    v = dict(
        tableA="\n".join(rows), gA=f"{A['gain_005']:.2f}", tA=f"{A['t_005']:.3f}", gB=f"{B['gain_pi']:.2f}", tB=f"{B['t_pi']:.3f}",
        pulse=f"{S['pulse_005']:.4f}$\\,c$", pulseerr=f"${sci(S['pulse_err'], 1)}$", csnear=f"{A['cs_near']:.0f}", lam3near=f"{A['lam3_near']:.3f}",
        rhomax=sci(A["rho_max"]), Lam=f"{A['Lambda_eV']:.0f}", tH=f"{A['hubble_yr']:.0f}", ydil=f"${sci(A['y_after_double'])}$",
        colf=f"{S['collide_front']:.3f}$\\,c$", colfe=f"{S['collide_front_exact']:.3f}$\\,c$", flux=f"{A['flux_over_rho_c']:.2f}",
        slab=f"{S['slab_collapse']:.2f}", cyl=f"{S['cyl_grad_300']:.0f}", cyla=f"{S['cyl_asym_300']:.0f}",
        frac=f"${sci(1e6 / (4 * np.pi * (D_LY * LY) ** 2))}$", uvcs=f"{A['uv_cs']:.3f}", boost=f"{A['boost_ctc']:.3f}",
        cpar=f"{A['cpar_m005']:.3f}", tpar=f"{A['t_m005']:.2f}", Igain=f"{A['charge_gain']:.3f}", Jen=f"{A['charge_energy']:.1f}",
        rV1yr=f"{1 / A['charge_gain']:.1f}", dis=f"{A['disformal_gain_us']:.2f}", tail=f"${sci(B['tail_t2'], 1)}$",
        thgw=f"{sci(B['gw_theta'])}", Rgw=f"{sci(B['gw_Rmin_ly'])}", gwgain=f"${sci(B['gw_gain_10ly_s'], 1)}$",
        nec=sci(C["nec0"], 3), anec=sci(C["anec_si"], 3), mtot=f"{C['total_msun']:.3f}", lam=f"{C['lam']:.4f}", lamM=f"{C['lam_matrix']:.4f}",
        lamT=f"{C['lam_time']:.4f}", Tun=f"{C['T_unstable']:.3f}", tau=f"{C['tau_100m_us']:.2f}", vmax=f"{C['vmax_100m']:.0f}",
        tcross=f"{C['cross_100m_s']:.1f}", tcoll=f"{C['coll_100m_us']:.0f}", amin=sci(C['a_min_human_m'], 1),
        resseed=f"${sci(K['res_seed'], 1)}$", resimg=f"${sci(K['res_image'], 1)}$", resprint=f"${sci(K['res_printed'], 1)}$",
        rsmin=f"{K['rs_ratio_min']:.2f}", rsmax=f"{K['rs_ratio_max']:.2f}", piN=f"{K['pi_N']:.2f}", weak=f"${K['weak']:.2f}$",
        tm=f"{K['t_matter']:.1f}", tf=f"{K['t_flat']:.1f}", fA=f"{X['f_A_01']:.3f}", fB=f"{X['f_B_01']:.3f}", cph=f"{X['counter_phase']:.2f}")
    claims = {
        "先端は光速(0.3%以内)、|y|<1e-4": abs(S["front_speed"] - 1) < 3e-3 and S["front_max_abs_y"] < 1e-4,
        "衝突境界が解析式と一致": abs(S["collide_front"] / S["collide_front_exact"] - 1) < 2e-3,
        "台は最後に零": S["slab_y_after"] < 1e-6,
        "紫外模型の群速度は c 以下": A["uv_vg_max"] < 1,
        "B の敷設で先着なし": B["build_best"] <= 1e-9 and B["pre_cone"] == 0,
        "C の負の固有値は一つ": C["n_unstable"] == 1,
        "3 通りの成長率が一致": max(abs(C[k] / C["lam"] - 1) for k in ("lam_time", "lam_matrix")) < 1e-4,
        "人の通過速度 0.03c": .025 < C["v_min_human"] / 299792458 < .035,
        "C' の残差": max(K["res_seed"], K["res_image"]) < 1e-40 and K["res_printed"] > 1 and 1e-5 < K["res_bad"] < 1e-3,
        "r_* は喉の外、φ 依存なら内": K["rs_ratio_min"] > 1 and K["phi_dep_ok"],
        "喉の源": abs(K["weak"] + 2 * K["pi_N"]) < 1e-3 and K["pi_N"] > 0,
        "喉の NEC の破れ": K["nec_throat"] < 0,
        "C' の通過は平坦より長い": K["t_matter"] > K["t_flat"],
        "逐次建設の Δ0 は全て負": X["max_delta_from_start"] < 0,
        "完成後の最大利得は gA": abs(X["seq_from_send_max"] - A["gain_005"]) < 1e-9,
    }
    bad = [k for k, ok in claims.items() if not ok]
    if bad:
        sys.exit("本文の主張と結果が合わない: " + ", ".join(bad))
    print(f"主張の照合 {len(claims)} 件: 一致")
    return v


def main():
    v = values()
    src = (ROOT / "paper_ja.tmpl.tex").read_text(encoding="utf-8")
    used = set(re.findall(r"\{\{(\w+)\}\}", src))
    if used != set(v):
        sys.exit(f"キーの不一致: 未定義 {used - set(v)}、未使用 {set(v) - used}")
    txt = re.sub(r"\{\{(\w+)\}\}", lambda m: v[m[1]], src)
    (ROOT / "paper_ja.tex").write_text("% 生成物。編集は paper_ja.tmpl.tex\n" + txt, encoding="utf-8")
    if not shutil.which("latexmk"):
        sys.exit("latexmk がないので PDF は作っていない")
    r = subprocess.run(["latexmk", "-lualatex", "-interaction=nonstopmode", "-halt-on-error", "paper_ja.tex"], cwd=ROOT, capture_output=True)
    log = (ROOT / "paper_ja.log").read_text(encoding="utf-8", errors="replace")
    bad = re.findall(r"(?:^! .*|LaTeX Warning: (?:Citation|Reference).*|Overfull \\hbox \([2-9]\d.*|Overfull \\hbox \(1\d{2}.*|Missing character.*)", log, re.M)
    print("latexmk", r.returncode, *sorted(set(bad))[:20], sep="\n  ")
    if r.returncode == 0:
        subprocess.run(["latexmk", "-c", "paper_ja.tex"], cwd=ROOT, capture_output=True)
        (ROOT / "paper_ja.bbl").unlink(missing_ok=True)
    sys.exit(r.returncode)


if __name__ == "__main__":
    main()
