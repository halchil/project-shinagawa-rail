# 作業規約

未来都市文明の成立条件を調べる研究リポジトリ。科学的誠実性が最優先。

## 守ること
- 文献は DOI を `scripts/verify_literature.py` で照合してから引用する。読んでいない文献の内容を書かない。
- 論文の数値は `sections/*.md` に手書きせず `{{key}}` とし、`scripts/build_paper.py` の `values()` で結果から計算する。文章の定性的な主張(「成立する」等)も再計算のたびに照合する。
- `paper_ja.md`, `paper_ja.tex`, `references.bib`, `catalog.csv`, `management/*.csv`, `research_management.xlsx`, `dashboard/data.js`, `papers/index.md` は生成物。直接編集しない。
- 第000論文 v0.1 は凍結。本文・数値・`configs/parameters.yaml` を変えず、変更候補は `management/reports/paper000_change_candidates.md` に書く。
- 論文・課題・実験の登録は `management/research_registry.yaml` を編集して `scripts/build_management.py` を実行する。仮説の判定基準は計算前に固定し、結果を見て変えない。
- パラメータには根拠区分 A–D と Level 0–6 を付ける。仮定(C)を事実のように書かない。
- `data/raw/` は書き換えない。都合の悪い結果も記録する。
- モデルを変えたら 全実験 → 図 → 論文 の順に再実行し、`logs/decisions.md` に理由と結果の変化を残す。

## コマンド
`uv run pytest` / `uv run ruff check src tests scripts experiments` / `uv run python experiments/run.py [EXP-xxx]` / `uv run python scripts/make_figures.py [番号]` / `uv run python scripts/build_paper.py [--no-pdf]`
第001論文: `experiments/run_multicell.py [EXP-1xx]` → `scripts/make_figures_001.py [番号]` → `scripts/build_paper_001.py` → `scripts/build_management.py`。全検査: `scripts/run_checks.py`(いずれも `uv run python`)。
Windows では `PYTHONUTF8=1` を設定する。

## 再開するとき
`logs/research_log.md` の末尾と `docs/open_problems.md` を読む。
