# 第0論文

原稿は `sections/`。`paper_ja.md`、`paper_ja.tex`、`paper_ja.pdf`、`references.bib`、`results/values.json`、`tables/` は生成物。

- 生成: `uv run python scripts/build_paper.py`
- 数値は `{{key}}` で書き、`results/EXP-xxx/` から計算して差し込む。未定義の key や存在しない図への参照があると停止する。
- 図の番号は本文ではファイル番号で書き、組版時に出現順へ変換する。
- 状態: 作業稿 0.1(査読前)。主張から結果への追跡表は付録D。
