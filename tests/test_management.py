"""研究管理の検証: 参照整合性、CSV・Excel・ダッシュボードが同じ内容を持つこと、論文の生成物。"""
import csv
import json
import re
import sys

import pytest

from shinagawa_rail.paths import ROOT

sys.path.insert(0, str(ROOT / "scripts"))
import build_management as bm  # noqa: E402

M, P1 = ROOT / "management", ROOT / "papers/001_multicellular_civilization"


@pytest.fixture(scope="module")
def reg():
    r, lit, data = bm.load()
    return r, bm.tables(r, lit, data)


def test_ids_unique_and_references_exist(reg):
    assert bm.check(*reg) == []


def test_check_detects_errors(reg):
    r = json.loads(json.dumps(reg[0], default=str))
    r["papers"][3]["depends_on"] = ["999"]
    assert any("999" in x for x in bm.check(r, reg[1]))


def test_csv_matches_registry(reg):
    for k, df in reg[1].items():
        if not k.startswith("_"):
            rows = list(csv.DictReader((M / f"{k}.csv").open(encoding="utf-8-sig")))
            assert len(rows) == len(df) and list(rows[0]) == list(df.columns), k
            assert [r[df.columns[0]] for r in rows] == df.iloc[:, 0].astype(str).tolist(), k


def test_72_parameters_and_12_known_issues(reg):
    p, i = reg[1]["parameter_registry"], reg[1]["issue_registry"]
    assert (p["使用論文"] == "000; 001").sum() == 72 and (i["発見元論文"] == "000").sum() >= 12


def test_no_fictional_progress(reg):
    p = reg[1]["paper_registry"].set_index("論文ID")
    assert (p.drop(index=["000", "001"])["進捗率"] == 0).all() and (p["進捗率"] < 1).all()


def test_excel_loads(reg):
    from openpyxl import load_workbook
    wb = load_workbook(M / "research_management.xlsx")
    assert len(wb.sheetnames) == 14 and [s[:2] for s in wb.sheetnames] == [f"{i:02d}" for i in range(14)]
    assert wb["01_論文一覧"].max_row == len(reg[1]["paper_registry"]) + 1
    for ws in wb.worksheets[1:]:
        assert ws.auto_filter.ref and ws.freeze_panes, ws.title
        assert not any(isinstance(c, str) and c.startswith("#") for row in ws.iter_rows(values_only=True) for c in row), ws.title


def test_dashboard_data_matches_registry(reg):
    t = (M / "dashboard/data.js").read_text(encoding="utf-8")
    d = json.loads(t[t.index("{"):t.rindex("}") + 1])
    for k in ("paper_registry", "parameter_registry", "hypothesis_registry", "issue_registry", "literature_registry"):
        assert len(d[k]) == len(reg[1][k]), k
    html = (M / "dashboard/index.html").read_text(encoding="utf-8")
    assert not re.search(r'(src|href)="https?://', html)              # 外部資源に依存しない


def test_dashboard_links_exist(reg):
    p = reg[1]["paper_registry"]
    for c in ("論文ファイル", "PDF"):
        assert all((ROOT / x).exists() for x in p[c] if x)


@pytest.mark.skipif(not (P1 / "results/values.json").exists(), reason="第001論文が未生成")
def test_paper_001_numbers_resolved_and_judgements_recorded():
    t = (P1 / "paper_ja.md").read_text(encoding="utf-8")
    assert not re.findall(r"\{\{[\w.]+\}\}|\bnan\b|\[\[", t)              # 数式の {{ は除く
    j = json.loads((P1 / "results/judgement.json").read_text(encoding="utf-8"))
    assert set(j) == {f"H{i}" for i in range(1, 9)}
    assert {v["verdict"] for v in j.values()} <= {"支持", "部分的に支持", "支持されない", "判断できない"}
