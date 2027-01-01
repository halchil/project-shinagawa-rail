"""第000論文の回帰確認。  使い方: uv run python scripts/check_regression_000.py

リポジトリを一時フォルダへ複製し、その中で EXP-001〜010 と本文生成をやり直して、作業前の sha256 と照合する。
元の成果物は書き換えない。結果は management/reports/regression_000.md に残す。
"""
import hashlib
import json
import math
import os
import shutil
import subprocess
import sys
import tempfile
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import pandas as pd

from shinagawa_rail.paths import ROOT

sys.stdout.reconfigure(encoding="utf-8")
P0 = "papers/000_minimum_viable_civilization"
sha = lambda p: hashlib.sha256(p.read_bytes()).hexdigest()


def differ(a: Path, b: Path) -> float:
    """CSVの数値列の最大相対差。形や文字列が違えば inf。"""
    x, y = pd.read_csv(a), pd.read_csv(b)
    if x.shape != y.shape or list(x) != list(y):
        return math.inf
    m = 0.0
    for c in x:
        if pd.api.types.is_numeric_dtype(x[c]) and pd.api.types.is_numeric_dtype(y[c]):
            same = (x[c] == y[c]) | (x[c].isna() & y[c].isna())
            d = ((x[c] - y[c]).abs() / x[c].abs().clip(lower=1e-9))[~same]
            m = max(m, float(d.max()) if len(d) else 0.0)
        elif not x[c].astype(str).equals(y[c].astype(str)):
            return math.inf
    return m


def main():
    base = dict(reversed(line.split(" *", 1)) if " *" in line else reversed(line.split(None, 1))
                for line in (ROOT / "management/reports/baseline_sha256_before_rev2.txt").read_text(encoding="utf-8").splitlines() if line.strip())
    base = {k.strip().removeprefix("./").replace("\\", "/"): v.strip().lower() for k, v in base.items()}
    frozen = {k: v for k, v in base.items() if k.startswith((P0 + "/", "results/EXP-0", "data/raw/", "data/processed/", "configs/parameters.yaml", "configs/baseline.yaml", "configs/scenarios/", "papers/follow_up"))}
    changed = [k for k, v in frozen.items() if not (ROOT / k).exists() or sha(ROOT / k) != v]
    with tempfile.TemporaryDirectory(ignore_cleanup_errors=True) as t:
        w = Path(t) / "repo"
        shutil.copytree(ROOT, w, ignore=shutil.ignore_patterns(".venv", ".git", "raw", "EXP-1*", "__pycache__", "001_multicellular_civilization"))
        (w / "papers/001_multicellular_civilization").mkdir(parents=True)
        env = os.environ | {"PYTHONPATH": str(w / "src"), "PYTHONUTF8": "1"}
        run = lambda *a: subprocess.run([sys.executable, *a], cwd=w, env=env, capture_output=True, text=True, encoding="utf-8", errors="replace")
        where = run("-c", "import shinagawa_rail; print(shinagawa_rail.__file__)").stdout.strip()
        assert str(w) in str(Path(where).resolve()) or Path(where).is_relative_to(w), f"複製ではなく元のコードを読んでいる: {where}"
        ids = [f"EXP-{i:03d}" for i in range(1, 11)]
        with ThreadPoolExecutor(3) as ex:
            res = dict(zip(ids, ex.map(lambda e: run("experiments/run.py", e), ids), strict=True))
        rows = []
        for e in ids:
            files = sorted(f.name for f in (ROOT / "results" / e).glob("*.csv"))
            new = w / "results" / e
            same = [f for f in files if (new / f).exists() and sha(new / f) == base.get(f"results/{e}/{f}")]
            dif = {f: (differ(ROOT / "results" / e / f, new / f) if (new / f).exists() else math.inf) for f in files if f not in same}
            rows.append(dict(id=e, exit=res[e].returncode, files=len(files), same=len(same), maxdiff=max(dif.values(), default=0.0), diff=dif))
        # 本文は、凍結した結果(複製へ戻す)から組み立てて照合する
        shutil.rmtree(w / "results")
        shutil.copytree(ROOT / "results", w / "results", ignore=shutil.ignore_patterns("EXP-1*"))
        b = run("scripts/build_paper.py", "--no-pdf")
        art = {f: (w / P0 / f).exists() and sha(w / P0 / f) == base.get(f"{P0}/{f}") for f in ("paper_ja.md", "paper_ja.tex", "abstract_en.md", "results/values.json")}
        fresh = {f: sha(w / P0 / f) if (w / P0 / f).exists() else None for f in art}
    ok = not changed and all(r["exit"] == 0 and r["maxdiff"] < 1e-6 for r in rows) and b.returncode == 0 and all(art.values())
    md = ["<!-- 自動生成: scripts/check_regression_000.py -->", "# 第000論文 v0.1 の回帰確認", "", f"総合判定: **{'合格' if ok else '不合格または差異あり'}**", "",
          f"- 凍結対象 {len(frozen)} ファイル(本文、PDF、図、結果、設定、データ)のうち、作業前の sha256 から変わったもの: **{len(changed)}**" + ("" if not changed else ": " + ", ".join(changed)),
          f"- 本文の再生成(終了コード {b.returncode}): " + "、".join(f"{k} {'一致' if v else '不一致'}" for k, v in art.items()),
          "- PDFは生成時刻を含むため、再生成物のハッシュ照合はしていない。既存PDFのハッシュ不変は1行目に含む。", "", "## 全実験の再実行(複製内)", "",
          "| 実験 | 終了コード | CSV数 | バイト一致 | 不一致ファイルの最大相対差 |", "|---|---|---|---|---|"]
    md += [f"| {r['id']} | {r['exit']} | {r['files']} | {r['same']} | {r['maxdiff']:.2e} |" for r in rows]
    (ROOT / "management/reports/regression_000.md").write_text("\n".join(md) + "\n", encoding="utf-8")
    print("\n".join(md))
    print(json.dumps(fresh), b.stderr[-800:], *[res[e].stderr[-400:] for e in ids if res[e].returncode], sep="\n")
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
