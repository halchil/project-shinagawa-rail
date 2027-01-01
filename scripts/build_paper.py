"""論文を組み立てる: sections/*.md + results/ → paper_ja.md → paper_ja.tex → paper_ja.pdf

本文中の {{key}} を実験結果から計算した値で置換する。未定義の key があれば停止する。
使い方: uv run python scripts/build_paper.py [--no-pdf]
"""
import csv
import json
import re
import shutil
import subprocess
import sys
from collections import Counter

import numpy as np
import pandas as pd

from shinagawa_rail import config
from shinagawa_rail.optimization.mvc import build
from shinagawa_rail.paths import PAPER, PROCESSED, RESULTS, ROOT
from shinagawa_rail.preprocessing.aggregate import NAMES_JA

sys.stdout.reconfigure(encoding="utf-8")
T = lambda e, t: pd.read_csv(RESULTS / e / f"{t}.csv")
J = lambda e: json.loads((RESULTS / e / "summary.json").read_text(encoding="utf-8"))
pct = lambda v, d=0: f"{v * 100:.{d}f}%"
num = lambda v, d=1: "―" if not np.isfinite(v) else f"{v:,.{d}f}"
inf = lambda v, d=1: "∞(実行不可能)" if not np.isfinite(v) else num(v, d)


def values() -> dict[str, str]:
    a, b, c9, s7 = J("EXP-001"), J("EXP-002"), J("EXP-009"), J("EXP-007")
    w = pd.read_csv(PROCESSED / "japan_wdi.csv").set_index("indicator")
    sc = T("EXP-003", "scenarios").set_index(["scenario", "q"])
    crit = T("EXP-003", "critical_q").set_index("scenario").q_critical
    mc = T("EXP-006", "quantiles").set_index(["scenario", "q"])
    sob = T("EXP-010", "sobol").set_index(["scenario", "parameter"]).ST
    dep = T("EXP-004", "dependence_population").set_index(["q", "import_cap"]).P_m
    irr = T("EXP-005", "irrigation").set_index(["scenario", "irrigation_m"]).area_m2_pc
    kr = T("EXP-005", "kanto_range").set_index(["scenario", "q", "irrigation_m"])
    qs, ea = T("EXP-005", "q_critical").set_index("automation").q_star, T("EXP-005", "energy_area")
    thr = T("EXP-005", "threshold").set_index(["threshold", "scenario"]).P_m
    sf, perc = T("EXP-008", "single_failure"), T("EXP-008", "percolation")
    imp = T("EXP-008", "import_stop").set_index("tau").remaining_output
    lr = T("EXP-007", "cases")
    par = config.parameter_table()
    n = Counter(v["ev"] for v in par.values())
    pc = perc[(perc.tau == .03)].set_index("removed")
    life = lambda t: num(lr[(lr.tfr.round(2) == t) & (lr.rho == .9) & (lr.reserve_years == 10)].T_service80.iloc[0], 0)
    lam = next(x for x in np.arange(.480, .55, .001) if build("S1", employment_ratio=x).solve("P").status == "optimal")
    P7 = {k: sc.loc[(k, .7), "P_m"] for k in ("S1", "S2", "S3", "S7")}
    minA = T("EXP-003", "composition").query("scenario=='S7' and q==1 and objective=='minA' and kind=='power'").value.sum()
    pop24 = w.loc["SP.POP.TOTL", "value"]
    v = dict(
        n_c=b["n"], slope=num(b["slope"], 2), slope_lo=num(b["slope_ci95"][0], 2), slope_hi=num(b["slope_ci95"][1], 2),
        min_imp=pct(b["min_import_share"], 1), elec_max=pct(b["electronics_max_domestic_share"], 0),
        rhoA=num(a["rho_A_20"], 2), rhoR=num(a["rho_reproduction_20"], 2), delta=num(a["depreciation"], 3),
        halving=num(s7["halving_no_reinvest_years"], 0), emp=num(a["employment_actual_m"]), emp_aut=num(a["employment_autarky_dta_m"]),
        min_share=pct(a["mining_import_share"]), elec=num(a["elec_total_gw"], 0), fuel=num(a["fuel_total_gw"], 0),
        feed=num(a["feedstock_gw"], 0), lam=pct(a["labour_per_capita_supply"], 1), npc=pct(a["labour_per_capita_needed"], 1),
        eimp14=num(w.loc["EG.IMP.CONS.ZS", "value_2014"]), eimp24=num(w.loc["EG.IMP.CONS.ZS", "value"]),
        arable=num(w.loc["AG.LND.ARBL.HA", "value"] / 1e4, 0), arable_pc=num(w.loc["AG.LND.ARBL.HA", "value"] * 1e4 / pop24, 0),
        forest=pct(w.loc["AG.LND.FRST.K2", "value"] / w.loc["AG.LND.TOTL.K2", "value"]), farm=num(c9["field_area_m2"], 0),
        rock_t=num(c9["rock_t_per_capita_base"], 0), rock_t90=num(c9["per_element_rock_t"]["cu"] * .1 / .5, 0),
        kanto_q=num(c9["kanto_q_max"], 0), kanto_heat=num(c9["kanto_heat_gw"], 0), vf_kw=num(c9["vertical_farm"]["power_kw"]),
        casc_B=pct(sf[(sf.tau == .05) & (sf.code == "B")].output_loss.iloc[0]), perc_scc=pct(pc.scc[.1] / pc.scc[0]),
        perc_fun=pct(pc.functional[.1]), imp_stop=pct(imp[.02]), imp_stop10=pct(imp[.1]),
        relax_gap=pct(T("EXP-009", "relaxation").gap.max(), 2), n_par=len(par), **{f"n_{k}": n[k] for k in "ABCD"},
        obs_d=pct(sc.loc[("S0", 1.0), "D"], 0), S1_07_P=num(P7["S1"]), S7_1_P=num(sc.loc[("S7", 1.0), "P_m"]),
        S2_1_P=num(sc.loc[("S2", 1.0), "P_m"]), S1_07_apc=num(sc.loc[("S1", .7), "area_per_capita_m2"], 0),
        S1_07_kw=num(sc.loc[("S1", .7), "power_per_capita_kw"]), S8b_1_kw=num(sc.loc[("S8b", 1.0), "power_per_capita_kw"]),
        S7_minA_kw=num(minA / sc.loc[("S7", 1.0), "P_at_minA"]), rock_S8a=num(sc.loc[("S8a", .7), "rock_t_pc"], 0),
        rock_S8b=num(sc.loc[("S8b", 1.0), "rock_t_pc"], 0), apc_dry=num(irr[("S1", .3)], 0),
        **{f"qc_{k}": num(crit[k], 2) for k in crit.index}, qs0=num(qs[0.0], 2), qs6=num(qs[0.6], 2),
        mc_S1_1_f=pct(mc.loc[("S1", 1.0), "feasible_fraction"]), mc_S1_07_f=pct(mc.loc[("S1", .7), "feasible_fraction"]),
                dep30=num(dep[(1.0, .3)]), ST_S1_q=num(sob[("S1", "living_standard")], 2),
        ST_S7_k=num(sob[("S7", "scale_multiplier")], 2), ST_S7_q=num(sob[("S7", "living_standard")], 2),
        ST_S7_a=num(sob[("S7", "automation")], 2), thr50=num(thr[(.5, "S7")]), T_rep=life(2.07), T_142=life(1.42), T_115=life(1.15),
        lam_flip=num(lam, 3), **{f"d{k}": pct(1 - P7[k] / P7["S1"]) for k in ("S2", "S3", "S7")},
        ea1=num(ea[ea.case == "dT=1K"].area_m2_pc.min(), 0), ea03=num(ea[ea.case == "dT=0.3K"].area_m2_pc.min(), 0),
        k_S7_lo=num(kr.loc[("S7", 1.0, .9), "P_min_m"]), k_S7_hi=num(kr.loc[("S7", 1.0, .9), "P_max_m"]),
        k_S7_E=num(kr.loc[("S7", 1.0, .9), "E_gw_at_max"], 0), k_S2_hi=num(kr.loc[("S2", 1.0, .9), "P_max_m"]),
        k_ratio=num(kr.loc[("S7", 1.0, .9), "E_gw_at_max"] / a["elec_total_gw"], 0))
    kreg = T("EXP-005", "kanto_region")
    kreg = kreg[np.isfinite(kreg.P_kanto_m) & np.isclose(kreg.q, 1.0)].groupby("scenario").automation.min()
    au = T("EXP-005", "automation").query("q==1.0")
    d1 = dep[1.0][np.isfinite(dep[1.0])]
    pa = T("EXP-004", "area_energy").query("scenario=='S7' and objective=='P'").sort_values("A_kkm2")
    pa1 = pa[pa.vf_share < 1e-3].iloc[0]
    kap = T("EXP-005", "scale").query("scenario=='S7'").set_index("kappa").P_m
    r7, near = mc.loc[("S7", 1.0)], lambda x: kap.iloc[np.argmin(abs(np.log(kap.index.to_numpy() / x)))]
    cp = T("EXP-003", "composition").query("scenario=='S7' and q==1 and objective=='minA'").set_index("item").value
    farm = cp["農地(露地)"].iloc[0] if hasattr(cp["農地(露地)"], "iloc") else cp["農地(露地)"]
    v |= dict(mc_S7_1_inf=pct(1 - r7.feasible_fraction), mc_S7_1_p5=num(r7.p5), mc_S7_1_p95=num(r7.p95, 0), mc_ratio=num(r7.p95 / r7.p5, 0),
              vf_minA=pct(1 - farm * 1e3 / c9["field_area_m2"] / sc.loc[("S7", 1.0), "P_at_minA"]),
              rock_total=num(sc.loc[("S8b", 1.0), "rock_t_pc"] * sc.loc[("S8b", 1.0), "P_m"] / 100),
              dep_first=pct(d1.index[0]), dep_firstP=num(d1.iloc[0]), pa_A1=num(pa1.A_kkm2), pa_P1=num(pa1.P_m), pa_E1=num(pa1.E_gw, 0),
              pa_A0=num(pa.A_kkm2.iloc[0]), pa_P0=num(pa.P_m.iloc[0]), pa_E0=num(pa.E_gw.iloc[0], 0), kap_lo=num(near(.1)), kap_hi=num(near(3), 0),
              alpha_first=num(au[np.isfinite(au.P_m)].automation.min(), 2), S1_07_A=num(sc.loc[("S1", .7), "A_kkm2"]),
              **{f"k_a_{k}": num(kreg[k], 3) for k in kreg.index})
    os_ = T("EXP-002", "observed_scale").query("threshold==0.7")
    v["table_scale"] = "| 部門 | 規模 $M_s$ | 基準となった国 |\n|---|---:|---|\n" + "\n".join(
        f"| {NAMES_JA[r.sector]} | {r.min_output_bn:.1f} | {r.country} |" for r in os_.itertuples())
    rows = []
    for k, spec in config.scenarios().items():
        x, y = sc.loc[(k, 1.0)], sc.loc[(k, .7)]
        rows.append(f"| {k} | {spec['name']} | {num(crit.get(k, np.nan), 2)} | {num(x.P_m)} | {num(x.A_kkm2)} | {num(x.E_gw, 0)} "
                    f"| {num(y.P_m)} | {num(y.A_kkm2)} | {num(y.E_gw, 0)} |")
    v["table_scenarios"] = ("| | シナリオ | $q^*$ | $P$ (q=1) [百万人] | $A$ [千km²] | $G$ [GW] | $P$ (q=0.7) [百万人] | $A$ [千km²] | $G$ [GW] |\n"
                            "|--|------|--:|--:|--:|--:|--:|--:|--:|\n" + "\n".join(rows))
    v["table_mc"] = "| シナリオ | $q$ | 実行可能な標本 | 5% | 50% | 95% |\n|---|---:|---:|---:|---:|---:|\n" + "\n".join(
        f"| {i[0]} | {i[1]} | {pct(r.feasible_fraction)} | {inf(r.all_p5)} | {inf(r.all_p50)} | {inf(r.all_p95)} |" for i, r in mc.iterrows())
    v["table_params"] = "| 記号名 | 基準値 | 範囲 | 単位 | 区分 | Level |\n|:-------------|--:|:----|:-----|:-:|:-:|\n" + "\n".join(
        f"| {k.replace('_', chr(92) + '_')} | {p['value']} | {p['low']}–{p['high']} | {p['unit'].replace('$', chr(92) + '$')} | {p['ev']} | {p['level']} |" for k, p in par.items())
    return {k: str(x) for k, x in v.items()}


def main():
    v = values()
    txt = "\n".join(p.read_text(encoding="utf-8") for p in sorted((PAPER / "sections").glob("*.md")))
    missing = sorted(set(re.findall(r"\{\{(\w+)\}\}", txt)) - set(v))
    if missing:
        sys.exit(f"未定義の値: {missing}")
    txt = re.sub(r"\{\{(\w+)\}\}", lambda m: v[m[1]], txt)
    # 図番号: 出現順に付番し、本文の参照(ファイル番号)を対応させる
    order = {int(f): i + 1 for i, f in enumerate(re.findall(r"\(figures/fig(\d+)_", txt))}
    refs = {int(x) for x in re.findall(r"図(\d+)", txt)}
    if refs - set(order):
        sys.exit(f"図が存在しない参照: {refs - set(order)}")
    txt = re.sub(r"図(\d+)", lambda m: f"図{order[int(m[1])]}", txt)
    for f in re.findall(r"\((figures/[^)]+)\)", txt):
        assert (PAPER / f).exists(), f
    cited = sorted(set(re.findall(r"@([LD]\d{3})", txt)))
    cat = {r["id"]: r for r in csv.DictReader((ROOT / "literature/catalog.csv").open(encoding="utf-8"))}
    dat = {"D001": "World Input-Output Database 2016 Release. DataverseNL. https://doi.org/10.34894/PJ2M1C",
           "D004": "World Input-Output Database 2013 Release (Environmental Accounts). DataverseNL. https://doi.org/10.34894/XDTAUZ",
           "D010": "World Bank, World Development Indicators. https://api.worldbank.org/v2/"}
    title = "高度技術文明の自律持続可能性に関する統合的研究"
    sub = "エネルギー・物質・情報・人口の制約に基づく最小文明圏の数理モデル"
    (PAPER / "results/values.json").write_text(json.dumps(v, ensure_ascii=False, indent=1), encoding="utf-8")
    md = re.sub(r"!\[([^\]]+)\]\(figures/fig(\d+)_", lambda m: f"![図{order[int(m[2])]} {m[1]}](figures/fig{m[2]}_", txt)
    md = re.sub(r"^(!\[(図[^\]]+)\]\([^)]+\))$", r"\1\n\n*\2*", md, flags=re.M).replace(" {-}", "")
    md = re.sub(r"\[(@[LD]\d{3}(?:; @[LD]\d{3})*)\]", lambda m: "[" + m[1].replace("@", "") + "]", md)
    lst = "\n".join(f"- **[{k}]** " + (f"{cat[k]['authors']} ({cat[k]['year']}). {cat[k]['title']}. *{cat[k]['container']}*. {cat[k]['url']}"
                                        f"({'抄録確認' if cat[k]['verification'] == 'abstract_read' else '書誌のみ確認'})" if k in cat else dat[k]) for k in cited)
    n, out, app = 0, [], False
    for line in md.splitlines():            # Markdown 版の章番号
        if line.startswith("# "):
            app = line in ("# 要旨", "# 付録")
            if not app:
                n, m = n + 1, 0
                line = f"# 第{n}章 {line[2:]}"
        elif line.startswith("## ") and not app:
            m += 1
            line = f"## {n}.{m} {line[3:]}"
        out.append(line)
    (PAPER / "paper_ja.md").write_text(
        f"<!-- 自動生成: scripts/build_paper.py。編集は sections/ で行うこと -->\n\n# {title}\n\n**― {sub} ―**\n\n作業稿 0.1(査読前)\n\n"
        + "\n".join(out) + f"\n\n# 参考文献\n\n{lst}\n", encoding="utf-8")
    en = (PAPER / "abstract_en.tmpl.md").read_text(encoding="utf-8")
    (PAPER / "abstract_en.md").write_text("<!-- 自動生成: abstract_en.tmpl.md を編集すること -->\n\n"
                                          + re.sub(r"\{\{(\w+)\}\}", lambda m: v[m[1]], en), encoding="utf-8")
    (PAPER / "tables").mkdir(exist_ok=True)
    for k in (k for k in v if k.startswith("table_")):
        (PAPER / f"tables/{k}.md").write_text(v[k] + "\n", encoding="utf-8")
    src = PAPER / "results/_build.md"
    src.write_text(txt.replace(".svg)", ".pdf)") + "\n\n# 参考文献 {-}\n\n::: {#refs}\n:::\n", encoding="utf-8")
    hdr = PAPER / "results/_header.tex"
    hdr.write_text(r"""\usepackage{caption}\captionsetup[table]{labelformat=empty}\captionsetup{font=small}
\usepackage{etoolbox}\AtBeginEnvironment{longtable}{\footnotesize}
\setkeys{Gin}{width=0.92\linewidth,height=0.42\textheight,keepaspectratio}
\renewcommand{\figurename}{図}\AtBeginDocument{\renewcommand{\figurename}{図}\renewcommand{\contentsname}{目次}}
\floatplacement{figure}{htbp}
""".replace(r"\floatplacement", "\\usepackage{float}\\floatplacement"), encoding="utf-8")
    subprocess.run(["pandoc", str(src), "-f", "markdown", "-s", "-o", str(PAPER / "paper_ja.tex"), "--citeproc", "--bibliography",
                    str(PAPER / "references.bib"), "--number-sections", "--toc", "--toc-depth=1", "-H", str(hdr), "-V", "documentclass=ltjsarticle",
                    "-V", "classoption=a4paper", "-V", "luatexjapresetoptions=haranoaji", "-V", "colorlinks=true",
                    "-V", "geometry:margin=25mm", "-M", f"title={title}", "-M", f"subtitle={sub}", "-M", "date=作業稿 0.1(査読前) 2026年12月31日",
                    "-M", "link-citations=true"], check=True)
    src.unlink()
    hdr.unlink()
    print("figures:", len(order), "citations:", len(cited), "values:", len(v))
    if "--no-pdf" in sys.argv or not shutil.which("lualatex"):
        print("PDF は生成していない")
        return
    r = subprocess.run(["latexmk", "-lualatex", "-interaction=nonstopmode", "-halt-on-error", "paper_ja.tex"], cwd=PAPER, capture_output=True)
    log = (PAPER / "paper_ja.log").read_text(encoding="utf-8", errors="replace")
    bad = [x for x in log.splitlines() if x.startswith("!") or "Missing character" in x or "undefined" in x]
    print("latexmk exit", r.returncode, "| 問題行:", len(bad), *sorted(set(bad))[:15], sep="\n  ")
    subprocess.run(["latexmk", "-c", "paper_ja.tex"], cwd=PAPER, capture_output=True)
    sys.exit(r.returncode)


if __name__ == "__main__":
    main()
