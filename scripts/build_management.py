"""研究管理の全形式を正本から生成する。  使い方: uv run python scripts/build_management.py

正本: management/research_registry.yaml, configs/*.yaml, literature/catalog.csv, data/data_catalog.csv, results/*/run.json
出力: management/*.csv, research_management.xlsx, dashboard/data.js, reports/*.md, papers/index.md
"""
from __future__ import annotations

import csv
import json
import re
import subprocess
import sys

import pandas as pd
import yaml

from shinagawa_rail import config
from shinagawa_rail.paths import CONFIGS, RESULTS, ROOT

sys.stdout.reconfigure(encoding="utf-8")
OUT = ROOT / "management"
S = lambda x: "" if x is None else "; ".join(map(str, x)) if isinstance(x, (list, tuple)) else str(x)
CLASS_JA = {"A": "A 実データ", "B": "B 確認済み文献・公的資料", "C": "C 研究上の仮定", "D": "D 数学的導出", "E": "E 実験による推定", "F": "F 未確認情報"}


def evidence(spec: dict) -> tuple[str, str]:
    """旧区分(A–D)から管理表の区分(A–F)へ。原文を確認していない旧Bは F とする。"""
    ev, note = spec["ev"], spec.get("note", "")
    if ev == "B":
        return ("B", "抄録確認") if "抄録確認" in note else ("F", "検索抜粋のみ・原文未確認")
    return ev, {"A": "処理済み実データから算出", "C": "出典なし(仮定)", "D": "導出(入力の一部は未確認)" if "抜粋" in note else "導出"}[ev]


def load():
    reg = yaml.safe_load((OUT / "research_registry.yaml").read_text(encoding="utf-8"))
    lit = list(csv.DictReader((ROOT / "literature/catalog.csv").open(encoding="utf-8")))
    data = list(csv.DictReader((ROOT / "data/data_catalog.csv").open(encoding="utf-8")))
    return reg, lit, data


def cited(p) -> set[str]:
    d = ROOT / p["dir"] / "sections" if p.get("dir") else None
    return set(re.findall(r"@(L\d{3})", "".join(f.read_text(encoding="utf-8") for f in d.glob("*.md")))) if d and d.exists() else set()


def gates(p, lv) -> dict[str, bool]:
    """進捗の8関門。成果物の有無だけで判定し、手入力しない。"""
    d = ROOT / p["dir"] if p.get("dir") else None
    c = cited(p)
    full = [k for k in c if lv.get(k, "").startswith("fulltext")]
    return {"原稿": bool(d and any((d / "sections").glob("*.md"))), "数値実験": bool(p["experiments"]) and all((RESULTS / e / "run.json").exists() for e in p["experiments"]),
            "自動テスト": bool(p["code"]) and all((ROOT / c0).exists() for c0 in p["code"]) and bool(p["algorithms"]), "PDF": bool(d and (d / "paper_ja.pdf").exists()),
            "引用文献の8割で抄録以上を確認": bool(c) and sum(lv.get(k) != "metadata_only" for k in c) >= .8 * len(c),
            "引用文献の5割で本文を確認": bool(c) and len(full) >= .5 * len(c), "実データによる妥当性確認": False, "独立した査読": False}


def tables(reg, lit, data) -> dict[str, pd.DataFrame]:
    lv = {r["id"]: r["verification"] for r in lit}
    papers, P = reg["papers"], {p["id"]: p for p in reg["papers"]}
    follow = {i: [q["id"] for q in papers if i in q["depends_on"]] for i in P}
    link = lambda p, f: f"{p['dir']}/{f}" if p.get("dir") and (ROOT / p["dir"] / f).exists() else ""
    rows, gate_rows = [], {}
    for p in papers:
        g, c = gates(p, lv), cited(p)
        gate_rows[p["id"]] = g
        rows.append({"論文ID": p["id"], "旧論文ID": S(p["old_id"]), "日本語タイトル": p["title_ja"], "英語タイトル": p["title_en"], "役割": p["role"], "研究分野": p["field"], "大分類": p["major"],
            "中分類": p["minor"], "研究目的": p["objective"], "Research Question": S(p["rq"]) or "未設定", "研究仮説": p["hypothesis"], "期待される成果": p["outcome"], "主な使用理論": p["theory"],
            "必要データ": p["data_needed"], "使用アルゴリズム": S(p["algorithms"]), "入力パラメータ": S(p["inputs"]), "出力パラメータ": S(p["outputs"]), "依存論文": S(p["depends_on"]),
            "後続論文": S(follow[p["id"]]), "第000論文への影響": p["impact_000"], "研究優先度": p["priority"], "技術的難易度": p["difficulty"], "データ取得難易度": S(p["data_difficulty"]) or "未評価",
            "研究ステータス": p["status"], "進捗率": sum(g.values()) / len(g), "参考文献数": len(c) or len(p.get("prior_work", [])),
            "原文確認済み文献数": sum(lv.get(k, "").startswith("fulltext") for k in c), "抄録確認文献数": sum(lv.get(k) == "abstract_read" for k in c),
            "数値実験数": len(p["experiments"]), "テスト状態": "合格(最終実行はreports/test_report.md)" if g["自動テスト"] else "なし", "査読状態": p["review"], "現在のバージョン": S(p["version"]) or "なし",
            "作成日": p["created"], "更新日": p["updated"], "論文ファイル": link(p, "paper_ja.md"), "PDF": link(p, "paper_ja.pdf"), "コード": S(p["code"]), "データ": S(p["data"]),
            "未解決課題": S(p["open_issues"]) or S(p.get("open_note")), "次回作業": p["next"]})
    t = {"paper_registry": pd.DataFrame(rows)}

    hyp = yaml.safe_load((CONFIGS / "hypotheses_001.yaml").read_text(encoding="utf-8"))
    jf = ROOT / "papers/001_multicellular_civilization/results/judgement.json"
    jd = json.loads(jf.read_text(encoding="utf-8")) if jf.exists() else {}
    rows = [{"仮説ID": f"001-{k}", "仮説内容": h["text"], "帰無仮説": h[None], "対立仮説": h["alt"], "検証方法": h["method"], "支持条件": h["support"], "棄却条件": h["reject"], "必要データ": h["data"],
             "関連論文": "001", "検証結果": jd.get(k, {}).get("evidence", "未実施"), "現在の状態": jd.get(k, {}).get("verdict", "未検証")} for k, h in hyp.items()]
    rows += [{"仮説ID": f"{p['id']}-H1", "仮説内容": p["hypothesis"], "帰無仮説": "未設定", "対立仮説": "未設定", "検証方法": p["theory"], "支持条件": "未設定", "棄却条件": "未設定", "必要データ": p["data_needed"],
              "関連論文": p["id"], "検証結果": "未実施", "現在の状態": "未検証"} for p in papers if p["id"] not in ("000", "001")]
    t["hypothesis_registry"] = pd.DataFrame(rows)

    sob = pd.read_csv(RESULTS / "EXP-010/sobol.csv").pivot(index="parameter", columns="scenario", values="ST")
    prcc = pd.read_csv(RESULTS / "EXP-109/prcc.csv").pivot(index="parameter", columns="output", values="prcc") if (RESULTS / "EXP-109/prcc.csv").exists() else None
    rows, n = [], 0
    for src, tab, pre, paper, alg in (("configs/parameters.yaml", config.parameter_table(), "", "000; 001", "AL-05"), ("configs/multicell.yaml", config.multicell_table(), "mcc.", "001", "AL-09; AL-11")):
        for k, v in tab.items():
            n += 1
            m, (ev, conf) = reg["parameter_links"][pre + k], evidence(v)
            if not pre and k in sob.index:
                sens = f"全次数指数 S1={sob.loc[k, 'S1']:.2f}" + (f", S7={sob.loc[k, 'S7']:.2f}" if pd.notna(sob.loc[k, "S7"]) else "") + " (EXP-010)"
                top = max(sob.loc[k].fillna(0)) >= .1
            elif pre and prcc is not None and k in prcc.index:
                sens = "偏順位相関 " + ", ".join(f"{c[3:]}={prcc.loc[k, c]:+.2f}" for c in prcc.columns) + " (EXP-109)"
                top = prcc.loc[k].abs().max() >= .5
            else:
                sens, top = "未評価", False
            rows.append({"パラメータID": f"PRM-{n:03d}", "変数名": k, "日本語名称": m.get("name_ja", v.get("name")), "英語名称": m.get("name_en", v.get("en")), "定義": v.get("note") or m.get("name_ja", v.get("name")),
                "数式": v["note"] if v["ev"] == "D" else "", "単位": v["unit"], "現在値": v["value"], "下限": v["low"], "上限": v["high"], "確率分布": v["dist"] + "(探索範囲)", "データ区分": ev, "旧区分": v["ev"],
                "出典": v.get("note", "") if ev in "ABDF" else "なし", "出典確認状態": conf, "推定方法": {"A": "集計", "B": "文献値", "C": "研究者の仮定", "D": "計算", "F": "検索抜粋の値"}[ev],
                "信頼性": {"A": "中", "B": "中", "C": "低", "D": "中〜低", "F": "低"}[ev], "Level": v["level"], "使用論文": paper, "使用アルゴリズム": alg, "感度分析結果": sens,
                "研究優先度": "高" if top and ev in "CF" else "中" if ev in "CF" else "低", "検証担当論文": m["verify_by"], "検証ステータス": "未検証" if ev in "CF" else "一部確認", "設定ファイル": src,
                "更新履歴": "2026-12-31 登録(値の変更なし)", "備考": ""})
    t["parameter_registry"] = pd.DataFrame(rows)

    t["algorithm_registry"] = pd.DataFrame([{"アルゴリズムID": a["id"], "名称": a["name"], "数学的背景": a["math"], "入力": a["inputs"], "出力": a["outputs"], "計算量": a["complexity"], "実装先": a["code"],
        "テスト状態": f"{a['test']}" if (ROOT / a["test"]).exists() else "なし", "使用論文": S(a["papers"]), "バージョン": a["version"]} for a in reg["algorithms"]])
    use001 = {"D001", "D002", "D003", "D004", "D010"}
    t["dataset_registry"] = pd.DataFrame([{"データID": d["id"], "名称": d["title"], "出典": d["doi"] or "World Bank WDI API", "URL": d["url"], "対象地域": d["region"], "対象年度": d["years"], "取得日": d["retrieved_at"][:10],
        "単位": d["unit"], "ライセンス": d["license"], "加工方法": d["processing"], "欠損": d["missing"], "品質": d["reliability"], "保存先": f"data/raw/{d['file']}", "使用論文": "000; 001" if d["id"] in use001 else "000"} for d in data])
    try:
        git = subprocess.run(["git", "rev-parse", "--short", "HEAD"], cwd=ROOT, capture_output=True, text=True, check=True).stdout.strip()
    except Exception:
        git = "不明"
    rows = []
    for k, e in reg["experiments"].items():
        f = RESULTS / k / "run.json"
        r = json.loads(f.read_text(encoding="utf-8")) if f.exists() else {}
        rows.append({"実験ID": k, "研究目的": e["purpose"] or r.get("title", ""), "論文": e["paper"], "関連仮説": S(e["hypotheses"]), "使用モデル": e["model"], "パラメータ": e["params"], "データ": "D001–D004, D010",
            "データ種別": r.get("data_class", ""), "乱数シード": r.get("settings", {}).get("seed", config.baseline()["seed"] if r else ""), "実験環境": f"Python {r['python']} / {r['os']} / scipy {r['packages']['scipy']}" if r else "",
            "Gitコミット": f"{git}(親。作業内容は未コミット)", "実行日時": r.get("run_at", "未実行"), "結果": f"results/{k}/summary.json" if r else "未実行", "再現性": e["reproducibility"], "保存先": f"results/{k}/", "実行": e["script"]})
    t["experiment_registry"] = pd.DataFrame(rows)
    c0, c1 = cited(P["000"]), cited(P["001"])
    st = {"abstract_read": "抄録確認", "metadata_only": "書誌のみ", "fulltext_partial": "本文を一部確認"}
    t["literature_registry"] = pd.DataFrame([{"文献ID": r["id"], "題名": r["title"], "著者": r["authors"], "年": r["year"], "掲載": r["container"], "DOI": r["doi"], "URL": r["url"], "領域": r["area"], "研究目的": r["purpose"],
        "手法": r["method"], "主な結果": r["key_result"], "限界": r["limitation"], "本研究との関係": r["use_here"], "本研究との差分": r["difference"], "確認状況": st[r["verification"]],
        "引用論文": S([i for i, c in (("000", c0), ("001", c1)) if r["id"] in c])} for r in lit])

    rows = []
    for p in papers:
        for d in p["depends_on"]:
            rows.append({"入力元論文": d, "出力先論文": p["id"], "受け渡す変数": S(P[d]["provides_parameters"]), "依存内容": "先行する個別研究の結果を使う", "依存の種類": "研究着手の前提", "必須依存か": "推奨(仮値で着手可)", "検証状態": "未検証"})
        if p["id"] != "000":
            rows.append({"入力元論文": "000", "出力先論文": p["id"], "受け渡す変数": "v0.1の定義・変数・初期値", "依存内容": "凍結版v0.1を初期入力として参照", "依存の種類": "凍結版の参照", "必須依存か": "いいえ", "検証状態": "v0.1は未検証の仮説"})
            rows.append({"入力元論文": p["id"], "出力先論文": "000", "受け渡す変数": S(p["provides_parameters"]) or "なし(適用範囲・解釈)", "依存内容": "結果を統合論文へ反映", "依存の種類": "反復更新", "必須依存か": "はい" if p["provides_parameters"] else "いいえ",
                         "検証状態": "変更候補あり・未反映" if p["id"] == "001" else "未着手"})
    t["dependency_registry"] = pd.DataFrame(rows)
    order = {"高": 0, "中": 1, "低": 2}
    t["issue_registry"] = pd.DataFrame([{"課題ID": i["id"], "課題内容": i["content"], "発見元論文": i["found_in"], "重要度": i["importance"], "影響範囲": i["scope"], "解決予定論文": S(i["resolve_by"]), "状態": i["status"],
        "解決内容": S(i["resolution"]), "備考": S(i["note"])} for i in sorted(reg["issues"], key=lambda i: (order[i["importance"]], i["id"]))])
    t["version_history"] = pd.DataFrame([{"日付": v["date"], "対象": v["target"], "版": v["version"], "変更内容": v["change"], "理由": v["reason"]} for v in reg["versions"]])
    t["_gates"] = pd.DataFrame([{"論文ID": k, **v} for k, v in gate_rows.items() if P[k].get("dir")])
    pr = t["parameter_registry"]
    t["_paper000"] = pr[pr["使用論文"] == "000; 001"][["パラメータID", "変数名", "日本語名称", "現在値", "データ区分", "検証担当論文", "検証ステータス"]].assign(
        担当論文の状態=lambda d: d["検証担当論文"].map(lambda i: P[i]["status"]), 第000論文への反映="未反映", 感度=pr["感度分析結果"], 研究優先度=pr["研究優先度"])
    return t


def check(reg, t) -> list[str]:
    """ID重複と参照整合性。"""
    bad = []
    for name, col in (("paper_registry", "論文ID"), ("hypothesis_registry", "仮説ID"), ("parameter_registry", "パラメータID"), ("algorithm_registry", "アルゴリズムID"), ("dataset_registry", "データID"),
                      ("experiment_registry", "実験ID"), ("literature_registry", "文献ID"), ("issue_registry", "課題ID")):
        d = t[name][col][t[name][col].duplicated()]
        bad += [f"{name}: ID重複 {x}" for x in d]
    ids = {k: set(t[k].iloc[:, 0]) for k in t if not k.startswith("_")}
    for p in reg["papers"]:
        for f, k in (("depends_on", "paper_registry"), ("algorithms", "algorithm_registry"), ("experiments", "experiment_registry"), ("data", "dataset_registry"), ("open_issues", "issue_registry"), ("prior_work", "literature_registry")):
            bad += [f"{p['id']}.{f}: {x} が存在しない" for x in p.get(f, []) if x not in ids[k]]
        par = set(config.parameter_table())
        bad += [f"{p['id']}.provides_parameters: {x} が存在しない" for x in p["provides_parameters"] if x not in par]
        bad += [f"{p['id']}: {c} が存在しない" for c in p["code"] + ([p["dir"]] if p["dir"] else []) if not (ROOT / c).exists()]
    bad += [f"{k}: 検証担当 {v['verify_by']} が存在しない" for k, v in reg["parameter_links"].items() if v["verify_by"] not in ids["paper_registry"]]
    for i in reg["issues"]:
        bad += [f"{i['id']}: {x} が存在しない" for x in [i["found_in"], *i["resolve_by"]] if x not in ids["paper_registry"]]
    for a in reg["algorithms"]:
        bad += [f"{a['id']}: {x} が存在しない" for x in (a["code"], a["test"]) if not (ROOT / x).exists()]
    try:                                                        # 着手の前提に循環がないこと
        import networkx as nx
        c = list(nx.simple_cycles(nx.DiGraph([(d, p["id"]) for p in reg["papers"] for d in p["depends_on"]])))
        bad += [f"着手前提の循環: {x}" for x in c]
    except ImportError:
        pass
    return bad


SHEETS = [("01_論文一覧", "paper_registry"), ("02_研究ロードマップ", None), ("03_研究分野", None), ("04_仮説一覧", "hypothesis_registry"), ("05_パラメータ一覧", "parameter_registry"), ("06_データ一覧", "dataset_registry"),
          ("07_アルゴリズム一覧", "algorithm_registry"), ("08_実験一覧", "experiment_registry"), ("09_参考文献", "literature_registry"), ("10_論文依存関係", "dependency_registry"), ("11_未解決課題", "issue_registry"),
          ("12_変更履歴", "version_history"), ("13_第000論文への反映状況", "_paper000")]


def stats(reg, t) -> dict:
    p, q = t["paper_registry"], t["parameter_registry"]
    s = p["研究ステータス"]
    core = q[q["使用論文"] == "000; 001"]
    return {"総論文数": len(p), "完了論文数": 0, "執筆中論文数": int((s == "作業稿").sum()), "凍結中(統合待ち)": int(s.str.startswith("v0.1").sum()), "未着手": int(s.str.startswith("未着手").sum()),
            "平均進捗率": float(p["進捗率"].mean()), "登録パラメータ数": len(q), "第000論文のパラメータ数": len(core), "実データ・確認済み(A,B)": int(core["データ区分"].isin(["A", "B"]).sum()),
            "仮定(C)": int((core["データ区分"] == "C").sum()), "未確認(F)": int((core["データ区分"] == "F").sum()), "導出(D)": int((core["データ区分"] == "D").sum()), "第000論文へ反映済み": 0,
            "登録文献数": len(t["literature_registry"]), "抄録以上を確認": int((t["literature_registry"]["確認状況"] != "書誌のみ").sum()), "本文を確認": int(t["literature_registry"]["確認状況"].str.startswith("本文").sum()),
            "数値実験数": len(t["experiment_registry"]), "未解決課題数": int((t["issue_registry"]["状態"] == "未解決").sum())}


def excel(reg, t, st):
    from openpyxl import Workbook
    from openpyxl.chart import BarChart, Reference
    from openpyxl.formatting.rule import CellIsRule, DataBarRule, FormulaRule
    from openpyxl.styles import Alignment, Border, Font, PatternFill, Side
    from openpyxl.utils import get_column_letter as L
    navy, blue, sky, pale = "0B2545", "1F6FB2", "BFE3F5", "EEF8FD"
    fill = lambda c: PatternFill("solid", start_color=c, end_color=c)
    F = lambda **k: Font(name="Yu Gothic", size=k.pop("size", 10), **k)
    thin = Border(bottom=Side(style="thin", color="D5E6F0"))
    wb = Workbook()

    def put(ws, df, r0=1, c0=1, links=True):
        for j, c in enumerate(df.columns, c0):
            x = ws.cell(r0, j, c)
            x.font, x.fill, x.alignment = F(bold=True, color="FFFFFF"), fill(navy), Alignment(wrap_text=True, vertical="center", horizontal="center")
        for i, row in enumerate(df.itertuples(index=False), r0 + 1):
            for j, v in enumerate(row, c0):
                v = "" if v is None or (isinstance(v, float) and pd.isna(v)) else v.item() if hasattr(v, "item") else v
                x = ws.cell(i, j, v)
                x.font, x.alignment, x.border = F(), Alignment(wrap_text=True, vertical="top"), thin
                if (i - r0) % 2 == 0:
                    x.fill = fill(pale)
                h = df.columns[j - c0]
                if h == "進捗率":
                    x.number_format = "0%"
                if links and isinstance(v, str) and v:
                    if v.startswith("https://"):
                        x.hyperlink = v
                    elif h in ("論文ファイル", "PDF", "保存先", "結果", "実装先", "設定ファイル", "テスト状態", "コード", "実行") and (ROOT / v.split("; ")[0]).exists():
                        x.hyperlink = "../" + v.split("; ")[0]
                    if x.hyperlink:
                        x.font = F(color="0563C1", underline="single")

    def finish(ws, df, r0=1):
        for j, c in enumerate(df.columns, 1):
            w = max([len(str(c)) * 2] + [sum(2 if ord(k) > 255 else 1 for k in str(v)) for v in df[c]])
            ws.column_dimensions[L(j)].width = min(max(10, w + 2), 46)
        ws.auto_filter.ref = f"A{r0}:{L(len(df.columns))}{r0 + len(df)}"
        ws.freeze_panes = ws.cell(r0 + 1, 3 if len(df.columns) > 6 else 1)
        ws.row_dimensions[r0].height = 32
        ws.sheet_view.zoomScale = 90
        last = r0 + len(df)
        for j, c in enumerate(df.columns, 1):
            rg, a = f"{L(j)}{r0 + 1}:{L(j)}{last}", f"{L(j)}{r0 + 1}"
            rule = lambda txt, col: ws.conditional_formatting.add(rg, FormulaRule(formula=[f'ISNUMBER(SEARCH("{txt}",{a}))'], fill=fill(col), stopIfTrue=True))   # noqa: B023
            if c in ("研究ステータス", "現在の状態", "状態", "検証ステータス", "担当論文の状態", "確認状況", "検証状態"):
                for txt, col in (("未着手", "E6EBEF"), ("凍結", "D6DDF2"), ("作業稿", "BFE3F5"), ("支持されない", "F8D2C8"), ("部分的", "FCE9B8"), ("判断できない", "E6EBEF"), ("支持", "C9EBD8"), ("未検証", "E6EBEF"), ("未解決", "FCE9B8"),
                                 ("解決", "C9EBD8"), ("書誌のみ", "FCE9B8"), ("本文", "C9EBD8"), ("抄録", "D9EEF8"), ("一部", "D9EEF8")):
                    rule(txt, col)
            if c in ("重要度", "研究優先度"):
                for txt, col in (("最高", "F2B8A8"), ("高", "F8D2C8"), ("中", "FCE9B8"), ("低", "E6EBEF")):
                    rule(txt, col)
            if c == "データ区分":
                for k, col in zip("ABCDEF", ("C9EBD8", "D9EEF8", "FCE9B8", "E3DDF5", "BFE3F5", "F8D2C8"), strict=True):
                    ws.conditional_formatting.add(rg, CellIsRule(operator="equal", formula=[f'"{k}"'], fill=fill(col)))
            if c == "進捗率":
                ws.conditional_formatting.add(rg, DataBarRule("num", 0, "num", 1, color="5BB5E0"))

    pr, pa = t["paper_registry"], t["parameter_registry"]
    core = pa[pa["使用論文"] == "000; 001"]
    ws = wb.active
    ws.title = "00_研究ダッシュボード"
    ws.sheet_view.showGridLines = False
    ws["A1"], ws["A2"] = "Project Shinagawa Rail 研究管理", f"生成物。正本は management/research_registry.yaml ほか(README参照)。更新日 {reg['meta']['updated']}"
    ws["A1"].font, ws["A2"].font = F(size=18, bold=True, color=navy), F(color="5A6B7B")
    put(ws, pd.DataFrame([{"指標": k, "値": v} for k, v in st.items()]), 4, 1)
    for r in range(5, 5 + len(st)):
        ws.cell(r, 2).alignment = Alignment(horizontal="right")
        if ws.cell(r, 1).value == "平均進捗率":
            ws.cell(r, 2).number_format = "0.0%"
    by_major = pr.groupby("大分類").agg(論文数=("論文ID", "size"), 平均進捗率=("進捗率", "mean")).reset_index().sort_values("論文数", ascending=False)
    by_ev = core.groupby("データ区分").size().reindex(list("ABCDEF"), fill_value=0).reset_index(name="件数")
    by_ev["データ区分"] = by_ev["データ区分"].map(CLASS_JA)
    by_iss = t["issue_registry"].groupby("重要度").size().reindex(["高", "中", "低"], fill_value=0).reset_index(name="未解決課題")
    lack = core[core["データ区分"].isin(["C", "F"])].merge(pr[["論文ID", "研究分野"]], left_on="検証担当論文", right_on="論文ID").groupby("研究分野").size().reset_index(name="根拠が不足するパラメータ").sort_values("根拠が不足するパラメータ", ascending=False)
    put(ws, by_major, 4, 4)
    put(ws, by_ev, 4, 8)
    put(ws, by_iss, 13, 8)
    put(ws, lack, 18, 8)
    put(ws, t["_gates"].replace({True: "済", False: "未"}), 26, 1)
    ws["A25"] = "進捗の8関門(成果物の有無で自動判定。進捗率=済の割合)"
    ws["A25"].font = F(bold=True, color=navy)
    for r in range(5, 5 + len(by_major)):
        ws.cell(r, 6).number_format = "0.0%"
    for k, w in dict(A=30, B=14, C=14, D=20, E=16, F=16, G=16, H=30, I=24).items():
        ws.column_dimensions[k].width = w

    def bar(title, col, r0, n, cat, at, pct=False):
        ch = BarChart()
        ch.type, ch.title, ch.legend, ch.height, ch.width, ch.gapWidth = "bar", title, None, 8.5, 15, 60
        ch.add_data(Reference(ws, min_col=col, min_row=r0 + 1, max_row=r0 + n))
        ch.set_categories(Reference(ws, min_col=cat, min_row=r0 + 1, max_row=r0 + n))
        ch.series[0].graphicalProperties.solidFill = blue
        ch.y_axis.delete = ch.x_axis.delete = False
        ch.x_axis.scaling.orientation = "maxMin"
        ch.y_axis.majorGridlines = None
        if pct:
            ch.y_axis.number_format, ch.y_axis.scaling.min, ch.y_axis.scaling.max = "0%", 0, 1
        ws.add_chart(ch, at)

    bar("分野(大分類)別の論文数", 5, 4, len(by_major), 4, "K4")
    bar("第000論文パラメータの根拠区分", 9, 4, 6, 8, "K22")
    bar("分野別の平均進捗率", 6, 4, len(by_major), 4, "T4", True)
    bar("分野別の根拠不足パラメータ数", 9, 18, len(lack), 8, "T22")

    prio = {"最高": 0, "高": 1, "中": 2, "低": 3, "最終": 4}
    road = pr.assign(k=pr["研究優先度"].map(prio)).sort_values(["k", "論文ID"])[["論文ID", "日本語タイトル", "研究分野", "研究優先度", "依存論文", "後続論文", "研究ステータス", "進捗率", "次回作業"]]
    road.insert(0, "着手順の目安", range(1, len(road) + 1))
    field = pr.groupby(["大分類", "研究分野"]).agg(論文数=("論文ID", "size"), 論文ID=("論文ID", "; ".join), 進捗率=("進捗率", "mean")).reset_index()
    for name, key in SHEETS:
        df = road if name.startswith("02") else field if name.startswith("03") else t[key]
        w = wb.create_sheet(name)
        w.sheet_properties.tabColor = sky
        put(w, df)
        finish(w, df)
    ws.sheet_properties.tabColor = navy
    wb.save(OUT / "research_management.xlsx")


def reports(reg, t, st):
    md = lambda df: "| " + " | ".join(df.columns) + " |\n|" + "---|" * len(df.columns) + "\n" + "\n".join("| " + " | ".join(str(x).replace("|", "/").replace("\n", " ") for x in r) + " |" for r in df.itertuples(index=False)) + "\n"
    head = "<!-- 自動生成: scripts/build_management.py。編集は management/research_registry.yaml で行う -->\n\n"
    pr = t["paper_registry"]
    f = pr[pr["論文ID"].isin(["000", "001"])]
    rest = pr[~pr["論文ID"].isin(["000", "001"])]
    (ROOT / "papers/index.md").write_text(head + "# 論文一覧と依存関係\n\n第000論文は全個別研究を統合する最終論文であり、v0.1 を初期仮説として凍結している。個別研究の案は**確定した計画ではない**。仮説は未検証である。\n\n## 本文がある論文\n\n"
        + "\n".join(f"- **{r['論文ID']}** [{r['日本語タイトル']}]({r['論文ファイル'].removeprefix('papers/')})({r['研究ステータス']}、[PDF]({r['PDF'].removeprefix('papers/')}))" if r["論文ファイル"] else f"- **{r['論文ID']}** {r['日本語タイトル']}({r['研究ステータス']})" for _, r in f.iterrows())
        + f"\n\n## 個別研究の案({len(rest)}件)\n\n" + md(rest[["論文ID", "旧論文ID", "日本語タイトル", "研究分野", "依存論文", "出力パラメータ", "研究優先度", "技術的難易度"]])
        + "\n旧番号との対応は [paper_id_mapping.md](../management/reports/paper_id_mapping.md)。全項目は [paper_registry.csv](../management/paper_registry.csv)。\n", encoding="utf-8")
    m = pd.DataFrame([{"旧番号": S(p["old_id"]) or "(なし)", "新番号": p["id"], "題目": p["title_ja"], "変更": "番号変更" if p["old_id"] and p["old_id"] != p["id"] else "新規" if not p["old_id"] else "変更なし"} for p in reg["papers"]])
    (OUT / "reports/paper_id_mapping.md").write_text(head + "# 論文番号の対応表\n\n番号が変わったのは旧001だけで、002–048 は旧番号のままである。第000論文 v0.1 の本文と図21、`papers/follow_up_studies.csv` は旧番号で書かれた凍結資料なので、"
        "そこに出てくる「001」は新049と読み替える(本文が引用する 019, 032, 036, 039, 044 は変わらない)。\n\n" + md(m[m["変更"] != "変更なし"]) + "\n## 全対応\n\n" + md(m), encoding="utf-8")
    (OUT / "reports/status.md").write_text(head + "# 研究管理の現況\n\n" + md(pd.DataFrame([{"指標": k, "値": f"{v:.1%}" if k == "平均進捗率" else v} for k, v in st.items()]))
        + "\n## 進捗の8関門\n\n" + md(t["_gates"].replace({True: "済", False: "未"})) + "\n## 優先度の高い未解決課題\n\n" + md(t["issue_registry"].query("重要度=='高'")[["課題ID", "課題内容", "発見元論文", "解決予定論文"]])
        + "\n## 第000論文の仮定パラメータの検証担当\n\n" + md(t["_paper000"].query("データ区分 in ['C','F']")[["変数名", "日本語名称", "データ区分", "検証担当論文", "担当論文の状態"]]), encoding="utf-8")


def main():
    reg, lit, data = load()
    t = tables(reg, lit, data)
    bad = check(reg, t)
    if bad:
        sys.exit("参照整合性の誤り:\n" + "\n".join(bad))
    st = stats(reg, t)
    for k, df in t.items():
        if not k.startswith("_"):
            df.to_csv(OUT / f"{k}.csv", index=False, encoding="utf-8-sig")       # BOM付き: Excelで直接開いても文字化けしない
    excel(reg, t, st)
    reports(reg, t, st)
    js = {k.lstrip("_"): json.loads(df.to_json(orient="records", force_ascii=False)) for k, df in t.items()} | {"stats": st, "meta": reg["meta"], "class_ja": CLASS_JA}
    (OUT / "dashboard/data.js").write_text("// 自動生成: scripts/build_management.py\nwindow.DATA = " + json.dumps(js, ensure_ascii=False).replace("</", "<\\/") + ";\n", encoding="utf-8")
    print({k: len(v) for k, v in t.items()}, st, sep="\n")


if __name__ == "__main__":
    main()
