"""results/ の数値を paper_ja.tmpl.tex に差し込み、本文の主張を照合して PDF を作る。
  --all    計算(run.py)と検査(pytest)も行う単一コマンド
  --no-pdf TeX の生成まで
"""
import json
import pathlib
import re
import shutil
import subprocess
import sys

ROOT = pathlib.Path(__file__).resolve().parents[1]
J = lambda n: json.loads((ROOT/f"results/{n}.json").read_text(encoding="utf8"))


def sci(x, n=1):
    m, e = f"{abs(x):.{n}e}".split("e")
    return rf"${'-' if x < 0 else ''}{m}\times10^{{{int(e)}}}$"


def up(x):
    """上界として 10 の冪に切り上げる"""
    import math
    return rf"$10^{{{math.ceil(math.log10(abs(x)))}}}$"


def values():
    m, of, ct, pr, cm = J("momenta"), J("offshell"), J("counter"), J("printed"), J("compare_WH02")
    res = {d: J(f"residual{d}") for d in (40, 80, 120)}
    R = lambda d, c, p, q: next(r for r in res[d] if (r["case"], r["point"], r["eq"]) == (c, p, q))
    reg = lambda k, v, t="poly-even", e=1e-5: next(r for r in J(f"regular_{k}") if (r["var"], r["test"], r["eps"], r["L"]) == (v, t, e, 1.0))["value"]
    A = {r["tag"]: r for k in ("comps", "seeds", "conv", "control") for r in J(f"pathA_{k}")}
    lim = {(r["case"], r["l"]): r for r in m["limit"]}
    e1, scan = lim["even+", 1e-6], m["scan"]
    PN, PR = of["P_N_image"], of["P_R_image"]
    lab = {"comps [(0, 0)]": r"$\delta g_{tt}$", "comps [(2, 2)]": r"$\delta g_{\theta\theta}$", "comps [(3, 3)]": r"$\delta g_{\phi\phi}$",
           "comps [(1, 1)]": r"$\delta g_{\ell\ell}$", "comps ['phi']": r"$\delta\phi$",
           "comps [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)]": "非対角6成分", "all, seed 2": "全11成分(乱数 2)",
           "all, seed 5": "全11成分(乱数 5)", "all, seed 6": "全11成分(乱数 6)"}
    z = lambda x: "$0$" if x == 0 else f"${x:.9f}$" if abs(x) > 1e-6 else sci(x)
    tab = "\n".join(f"{n} & {z(A[t]['total'])} & {z(A[t]['junction_prediction'])} & {sci(A[t]['diff'])}\\\\" for t, n in lab.items())
    ts = "\n".join(" & ".join([f"{r['alpha']:g}", f"{r['lam']:g}", f"{r['r0']:.3f}", f"{r['rstar_over_r0']:.3f}", f"{r['P_N']:.4f}", f"{r['P_R']:.4f}",
                               f"${r['sigma']:.3f}$", f"{r['p']:.3f}"]) + r"\\" for r in scan)
    base = scan[0]
    ab = [r for t, r in A.items() if t.startswith(("comps", "all", "grid 36")) and abs(r["junction_prediction"]) > 1e-3]
    abrel = max(abs(r["diff"]/r["junction_prediction"]) for r in ab)
    evenres = [float(r["rel"]) for r in res[120] if r["case"].startswith("even")]
    et = J("eternal")
    e0 = et[0]["runs"][-1]
    c = {r["quantity"]: r for r in cm}
    v = dict(ABrel=up(abrel), amax=f"{1/(.4**3*1.6**3):.2f}", r0=f"{base['r0']:.4f}", rs=f"{m['rstar_r']:.3f}", ls=f"{m['rstar_l']:.2f}",
             resprinted=f"{float(R(80, 'printed_F5', 'l=0.5', 'N')['rel']):.1f}", phi1=f"${pr['phi1_printed']:.4f}$",
             rspole=r"\mp" + sci(m["rstar"][-1]["dL_dphi2"]).strip("$"), res120=up(max(evenres)),
             resG4=sci(float(R(80, "G4+1e-6", "l=0.5", "N")["rel"])), resF5=sci(float(R(80, "F5+1e-6", "l=0.5", "N")["rel"])),
             resodd=f"{float(R(80, 'odd_left', 'l=0.5', 'N')['abs']):.4f}", resoddrel=f"{float(R(80, 'odd_left', 'l=0.5', 'N')['rel']):.3f}",
             PN=f"{PN:.5f}", PR=f"{PR:.5f}", tableAB=tab, Aoff=sci(A["off-throat l0=1.0 (derived F5)"]["total"]),
             Aoffprinted=f"${A['off-throat l0=1.0 (printed F5)']['total']:.2f}$",
             wI=f"${reg('I', 'N'):.5f}$", wII=f"${reg('II', 'N'):.5f}$", wRI=f"${reg('I', 'R'):.5f}$", wRII=f"${reg('II', 'R'):.5f}$",
             m2PN=f"{-2*PN:.5f}", m2PR=f"{-2*PR:.5f}", logRR=f"{m['log_kernel'][-1]['l_d2L_dR1dR1']:.2f}",
             sig=f"{base['sigma']:.3f}", p=f"{base['p']:.3f}", tablescan=ts,
             scanmax=up(max(max(abs(r["P_N"]-r["P_N_formula"]), abs(r["P_R"]-r["P_R_formula"])) for r in scan)),
             offdiff=up(max(r["diff"] for r in of["offshell"])) + " 以下", wIII=f"${reg('III', 'N'):.4f}$", m2PNseed=f"${-2*of['P_N_seed']:.4f}$",
             PNseed=f"{of['P_N_seed']:.3f}", seedpct=f"{100*(1-of['P_N_seed']/PN):.1f}", cmpN=sci(c["P_N(0+)"]["diff"]), cmpW=sci(c["一次変分 δN(0)=1"]["diff"]),
             cc0=f"{ct['c0']:.4f}", cc1=f"{ct['c1']:.4f}", etN=f"${e0['dS_N']:.1f}$", etR=f"${e0['dS_R']:.2f}$")
    cut = [abs(r["diff"]) for t, r in A.items() if t.startswith("cut")]
    odd = [abs(r["value"]) for k in ("I", "II", "III") for r in J(f"regular_{k}") if "odd" in r["test"]]
    Lw = [A[t]["total"] for t in ("all, seed 2", "all, seed 2, L=0.5", "all, seed 2, L=0.25")]
    ctl = [r for r in J("control") if r["eps"] in (0, 1e-6)]
    pq = J("printed")["ratio_rule_over_printed"]
    claims = {
        "A と B の一致": abrel < 1e-7,
        "対角外・ll・φ の変分は零": all(abs(A[t]["total"]) < 1e-9 for t in list(lab)[3:6]),
        "F5 だけが y^2 倍": all((("y^2 * 1" == s) if "F5" in q else s == "1") for q, s in pq.items()),
        "φ1 は dφ/dr": abs(pr["phi1_printed"] - pr["dphi_dr_at_r0"]) < 1e-12 and abs(pr["dphi_dl_at_0"]) < 1e-8,
        "E1 の残差は桁数とともに減る": all(float(R(120, "even", p, "N")["rel"]) < float(R(80, "even", p, "N")["rel"]) < 1e-20 for p in ("l=1e-6", "l=0.5", "l=20")),
        "40桁の 1e-6 は判定不能": float(R(40, "even", "l=1e-6", "N")["rel"]) > .1,
        "E2 の残差は桁数に依らない": R(40, "odd_left", "l=0.5", "N")["rel"] == R(120, "odd_left", "l=0.5", "N")["rel"],
        "E2 で w も反転しても同じ": R(80, "odd_left", "l=0.5", "N")["abs"] == R(80, "odd_left_flip", "l=0.5", "N")["abs"],
        "E1 の跳び": abs(e1["P_N"] + lim["even+", -1e-6]["P_N"]) < 1e-9,
        "E3 は跳びなし": abs(lim["even-", 1e-6]["P_N"] - lim["even-", -1e-6]["P_N"]) < 1e-9 and abs(lim["even-", 1e-6]["P_R"] - lim["even-", -1e-6]["P_R"]) < 1e-9,
        "P_φ, P_A, Q は零へ": max(abs(e1[q]) for q in ("P_phi", "P_A", "Q_N", "Q_R", "Q_phi")) < 1e-4,
        "σ<0, p>0、σ+p は両符号": all(r["sigma"] < 0 < r["p"] for r in scan) and len({r["sigma"] + r["p"] > 0 for r in scan}) == 2,
        "切り取りの差は ε^2": all(80 < cut[i]/cut[i+1] < 120 for i in range(2)),
        "台の幅に依らない": max(Lw) - min(Lw) < 1e-8,
        "I, II の収束": max(abs(reg(k, "N") + 2*PN) for k in ("I", "II")) < 1e-4 and max(abs(reg(k, "R") + 2*PR) for k in ("I", "II")) < 1e-4,
        "奇の試験関数は零": max(odd) < 1e-9,
        "δφ, δA は零へ": all(abs(reg(k, q)) < 1e-4 < abs(reg(k, q, e=1e-2)) for k in ("I", "II") for q in ("phi", "A")),
        "III は予想値へ": abs(reg("III", "N") + 2*of["P_N_seed"]) < 1e-4 and abs(reg("III", "R") + 2*of["P_R_seed"]) < 1e-4,
        "種の閉形式": abs(of["P_N_seed"] - of["seed_formula_P_N"]) < 1e-12,
        "反例は M=1 だけで零": all((abs(r["P_N_total"]) < 1e-9 and abs(r["P_R_total"]) < 1e-9) == (abs(r["M"] - 1) < 1e-9) for r in ct["masses"]),
        "c0 項の経路 A": all(abs(r["total"] - r["prediction"]) < 1e-7 for r in ct["pathA_c0_term"]),
        "Israel の対照": all(abs(r["dS"] - r["expected"]) < 1e-4 for r in ctl),
        "r_* は E1 の外、2206.11013 では内": all(r["rstar_over_r0"] > 1 for r in scan) and all(r["rstar"] < r["r0"] for r in et),
        "WH-02 の数値と一致": abs(c["P_N(0+)"]["diff"]) < 1e-6 and abs(c["一次変分 δN(0)=1"]["diff"]) < 1e-5,
    }
    bad = [k for k, ok in claims.items() if not ok]
    if bad:
        sys.exit("本文の主張と結果が合わない: " + ", ".join(bad))
    print(f"主張の照合 {len(claims)} 件: 一致")
    return v


def main():
    if "--all" in sys.argv:
        for c in ([sys.executable, "-X", "utf8", "code/run.py"], [sys.executable, "-X", "utf8", "-m", "pytest", "-q", "-n", "6"]):
            if subprocess.run(c, cwd=ROOT).returncode:
                sys.exit(f"失敗: {c}")
    v = values()
    src = (ROOT/"paper_ja.tmpl.tex").read_text(encoding="utf8")
    used = set(re.findall(r"\{\{(\w+)\}\}", src))
    if used != set(v):
        sys.exit(f"キーの不一致: 未定義 {used - set(v)}、未使用 {set(v) - used}")
    (ROOT/"paper_ja.tex").write_text("% 生成物。編集は paper_ja.tmpl.tex\n" + re.sub(r"\{\{(\w+)\}\}", lambda m: v[m[1]], src), encoding="utf8")
    if "--no-pdf" in sys.argv or not shutil.which("latexmk"):
        sys.exit("PDF は作っていない")
    r = subprocess.run(["latexmk", "-lualatex", "-interaction=nonstopmode", "-halt-on-error", "paper_ja.tex"], cwd=ROOT, capture_output=True)
    log = (ROOT/"paper_ja.log").read_text(encoding="utf8", errors="replace")
    bad = re.findall(r"(?:^! .*|LaTeX Warning: (?:Citation|Reference).*undefined.*|Overfull \\hbox.*|Missing character.*)", log, re.M)
    print("latexmk", r.returncode, *sorted(set(bad)), sep="\n  ")
    if r.returncode == 0:
        import pypdf
        d = pypdf.PdfReader(ROOT/"paper_ja.pdf")
        t = "\n".join(p.extract_text() for p in d.pages)
        print(f"PDF {len(d.pages)} ページ、未解決 {len(re.findall(r'[?][?]|{{', t))}、置換文字 {t.count(chr(0xfffd))}")
        subprocess.run(["latexmk", "-c", "paper_ja.tex"], cwd=ROOT, capture_output=True)
        (ROOT/"paper_ja.bbl").unlink(missing_ok=True)
    sys.exit(r.returncode)


if __name__ == "__main__":
    main()
