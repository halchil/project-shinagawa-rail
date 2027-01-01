# WH-03A スカラー場の喉近傍展開と奇関数延長

査読を受けていない作業稿。

| ファイル | 内容 |
|---|---|
| `paper_ja.pdf` | 論文 |
| `paper_ja.tmpl.tex` | 原稿。**編集するのはこのファイル**。`paper_ja.tex` は生成物 |
| `review_WH03.md` | WH-03 の主張ごとの維持・修正・撤回 |
| `master_entry.md` | 00_Master 用の要約 |
| `handoff_B.md` | WH-03B へ渡す左右の展開と運動量 |
| `derivations/` | 導出の要約 |
| `code/` | `model`(理論と背景)、`derive`(記号計算)、`numeric`(多倍長)、`local4d`(4次元の局所変分)、`fig5`(原著図5の照合)、`figures`、`build_paper`、`verify_refs` |
| `results/` | 数値(JSON、CSV)、`literature.md`、`refs_check.csv`、`run_log.txt` |
| `tests/` | 本文と別のパラメータでの検査 |

## 再現(Windows / PowerShell)

必要なもの:uv、TeX Live(LuaLaTeX、latexmk、原ノ味フォント)、游ゴシック(図)。

```powershell
cd WH03A
uv sync
uv run python -X utf8 code/build_paper.py --all   # 計算 → 検査 → 図 → 数値の差し込み → PDF
```

計算から PDF まで約90秒。`--all` を外すと、保存済みの結果から PDF だけを作る。本文の主張は `build_paper.py` が結果と照合し、合わなければ止まる。
`uv run python -X utf8 code/verify_refs.py` は DOI の照合(要ネットワーク)。

`results/fig5_sampled.csv` は、arXiv v2 のソースにある `images/phi.pdf` と `phi_first.pdf` から読み取った標本。作り直すには、展開した `images/` の場所を渡す:`uv run python -X utf8 code/fig5.py <images>`。原論文のファイルは同梱していない。

`code/build_common.py` は WH03A と WH03B で同じ写し。4次元の共変密度(`local4d.py` と `fourd.py`)も同じ著者(AI)が同じ公式から書いたもので、互いに独立な検証とは数えない。
