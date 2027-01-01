# 第001論文

**多細胞型文明における自律性と接続性の統合理論** ― 生物学的組織構造に着想を得た分散型高度技術文明の数理モデルと恒星間拡張可能性 ―

状態: 作業稿 0.1(査読前)。[PDF](paper_ja.pdf) / [Markdown](paper_ja.md) / [英文要旨](abstract_en.md) / [限界](limitations.md) / [自己レビュー](review/self_review.md)

| 場所 | 内容 | 編集 |
|---|---|---|
| `sections/`, `abstract_en.tmpl.md` | 原稿 | する |
| `review/` | 自己レビュー | する |
| `paper_ja.*`, `abstract_en.md`, `limitations.md`, `references.bib`, `tables/`, `appendix/`, `figures/`, `results/` | 生成物 | しない |
| `experiments/README.md` | 実験の所在 | する |

生成: `uv run python scripts/build_paper_001.py`。数値は `{{key}}`、判定に関わる文には `<!-- H5=支持されない -->` のような印を付ける。再計算した判定と印が食い違うと生成が止まる。図の番号はファイル番号で書き、組版時に出現順へ変わる。

モデルは `src/shinagawa_rail/multicell/`、設定は `configs/multicell.yaml`、判定基準は `configs/hypotheses_001.yaml` にある。
