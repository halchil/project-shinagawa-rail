"""全検査を実行し management/reports/test_report.md に記録する。  使い方: uv run python scripts/run_checks.py

実行できなかった検査は「未実行」と記録し、合格に数えない。
"""
import datetime
import os
import re
import shutil
import subprocess
import sys
import tempfile
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

from shinagawa_rail.paths import ROOT

sys.stdout.reconfigure(encoding="utf-8")
ENV = os.environ | {"PYTHONUTF8": "1"}
P1 = "papers/001_multicellular_civilization"
SCREENS = ["overview", "papers", "paper/001", "roadmap", "graph", "parameters", "hypotheses", "algorithms", "data", "experiments", "literature", "issues"]


def run(*a, timeout=600):
    r = subprocess.run(a, cwd=ROOT, env=ENV, capture_output=True, text=True, encoding="utf-8", errors="replace", timeout=timeout)
    return r.returncode, (r.stdout + r.stderr).strip()


def pytest(f):
    c, o = run(sys.executable, "-m", "pytest", "-q", "-p", "no:cacheprovider", f)
    return c == 0, o.splitlines()[-1] if o else ""


def lint():
    c, o = run("uv", "run", "ruff", "check", "src", "tests", "scripts", "experiments")
    return c == 0, o.splitlines()[-1]


def regression():
    c, _ = run(sys.executable, "scripts/check_regression_000.py")
    t = (ROOT / "management/reports/regression_000.md").read_text(encoding="utf-8")
    return c == 0, "凍結ファイルの変化 " + re.search(r"変わったもの: \*\*(\d+)", t)[1] + "件。詳細は regression_000.md"


def pdf():
    if not shutil.which("pdftotext"):
        return None, "pdftotext がない"
    _, info = run("pdfinfo", f"{P1}/paper_ja.pdf")
    _, txt = run("pdftotext", "-enc", "UTF-8", "-layout", f"{P1}/paper_ja.pdf", "-")
    _, fonts = run("pdffonts", f"{P1}/paper_ja.pdf")
    n = int(re.search(r"Pages:\s+(\d+)", info)[1])
    pages = txt.split("\f")[:n]
    empty = [i + 1 for i, p in enumerate(pages) if len(p.strip()) < 40]
    bad = [k for k in (r"\{\{\w+\}\}", r"\?\?", "undefined") if re.search(k, txt)]
    emb = all(re.search(r"\byes\b", x) for x in fonts.splitlines()[2:])
    figs = {int(x) for x in re.findall(r"図\s?(\d+):", txt)}
    want = len(re.findall(r"!\[図", (ROOT / P1 / "paper_ja.md").read_text(encoding="utf-8")))
    ok = not bad and emb and len(figs) == want and not empty
    return ok, f"{n}ページ、図の見出し {len(figs)}/{want}、フォント埋込 {'済' if emb else '不足'}、文字のないページ {empty or 'なし'}、未解決の参照 {bad or 'なし'}"


def dashboard():
    exe = next((p for p in (shutil.which("chrome"), r"C:\Program Files\Google\Chrome\Application\chrome.exe", r"C:\Program Files (x86)\Microsoft\Edge\Application\msedge.exe", shutil.which("chromium")) if p and Path(p).exists()), None)
    if not exe:
        return None, "Chrome / Edge がない"
    url = (ROOT / "management/dashboard/index.html").as_uri()

    def one(s):
        with tempfile.TemporaryDirectory(ignore_cleanup_errors=True) as t:
            _, o = run(exe, "--headless=new", "--disable-gpu", "--no-first-run", f"--user-data-dir={t}", "--allow-file-access-from-files", "--virtual-time-budget=3000", "--dump-dom", f"{url}#{s}", timeout=90)
        main = re.search(r"<main.*?</main>", o, re.S)
        body = main[0] if main else ""
        links = {x for x in re.findall(r'href="(\.\./\.\./[^"]+)"', body)}
        dead = [x for x in links if not (ROOT / x[6:]).exists()]
        return s, "<h1>" in body and len(body) > 800 and "見つかりません" not in body and "undefined" not in body, dead

    with ThreadPoolExecutor(4) as ex:
        res = list(ex.map(one, SCREENS))
    ng, dead = [s for s, ok, _ in res if not ok], sorted({d for *_, x in res for d in x})
    return not ng and not dead, f"{len(res)}画面を描画。失敗 {ng or 'なし'}、リンク切れ {dead or 'なし'}"


CHECKS = [("既存モデルの試験(第000論文)", lambda: pytest("tests/test_models.py")), ("既存MILPの試験(第000論文)", lambda: pytest("tests/test_mvc.py")), ("MCC-R1 の試験(第001論文)", lambda: pytest("tests/test_multicell.py")),
          ("研究管理・Excel・CSVの試験", lambda: pytest("tests/test_management.py")), ("静的検査 ruff", lint), ("第000論文の回帰", regression), ("第001論文PDFの検査", pdf), ("ダッシュボードの描画とリンク", dashboard)]


def main():
    t0 = time.time()

    def safe(f):
        try:
            return f()
        except (subprocess.TimeoutExpired, OSError) as e:
            return None, f"{type(e).__name__}: {e}"

    with ThreadPoolExecutor(4) as ex:
        res = list(ex.map(lambda c: safe(c[1]), CHECKS))
    lab = {True: "合格", False: "**不合格**", None: "**未実行**"}
    lines = ["<!-- 自動生成: scripts/run_checks.py -->", "# 検査結果", "", f"実行: {datetime.datetime.now():%Y-%m-%d %H:%M}、所要 {time.time() - t0:.0f} 秒", "", "| 検査 | 結果 | 内容 |", "|---|---|---|"]
    lines += [f"| {n} | {lab[ok]} | {m} |" for (n, _), (ok, m) in zip(CHECKS, res, strict=True)]
    lines += ["", "## 試験の対応", "", "| 要件 | 試験 |", "|---|---|", "| 単位 | `test_haul_units`, `test_layer_economy_units_and_balance` |", "| 質量・エネルギー収支 | `test_mass_balance_all_layers`(電力・燃料の層を含む。物理量のエネルギー収支は `test_mvc.py`) |",
              "| 流量保存 | `test_flow_conservation_potential` |", "| 孤立・全結合・N=1・容量0 | `test_isolated_cells_do_not_interact`, `test_complete_graph_algebraic_connectivity`, `test_single_cell_*`, `test_full_link_loss_equals_isolation`, `test_zero_capacity_stops_function` |",
              "| 自律性の範囲と需要0 | `test_autonomy_range_and_zero_demand`, `test_autonomy_closed_form` |", "| 小規模の既知問題 | `test_renewal_bifurcation`, `test_failure_distribution_matches_simulation`, `test_critical_delay_and_seed` |", "| 整数緩和 | `test_integer_relaxation_is_lower_bound` |",
              "| 複数乱数の再現性 | `test_seed_reproducibility` |", "| ID重複・参照 | `test_ids_unique_and_references_exist`, `test_check_detects_errors` |", "", "## 検査していないこと", "", "- 現実のデータによる妥当性の確認。", "- Microsoft Excel での表示(openpyxl で読み込み、内容と書式の設定だけを確認)。", "- 画面の見た目の自動判定(描画の有無とリンクだけを確認)。"]
    (ROOT / "management/reports/test_report.md").write_text("\n".join(lines) + "\n", encoding="utf-8")
    print("\n".join(lines[3:15]))
    sys.exit(0 if all(ok for ok, _ in res) else 1)


if __name__ == "__main__":
    main()
