# WH-03B 喉における作用の微分可能性と弱解

査読を受けていない作業稿。

| ファイル | 内容 |
|---|---|
| `paper_ja.pdf` | 論文 |
| `paper_ja.tmpl.tex` | 原稿。**編集するのはこのファイル**。`paper_ja.tex` は生成物 |
| `review_WH03.md` | WH-03 の主張ごとの維持・修正・撤回 |
| `master_entry.md` | 00_Master 用の要約 |
| `derivations/` | 導出の要約 |
| `code/` | `core`(理論、背景、縮約作用)、`oned`(有限作用差、発散、極限順序)、`fourd`(4次元の計算)、`figures`、`build_paper`、`verify_refs` |
| `results/` | 数値(JSON、CSV)、`literature.md`、`refs_check.csv`、`run_log.txt` |
| `tests/` | 本文と別のパラメータでの検査 |

## 再現(Windows / PowerShell)

必要なもの:uv、TeX Live(LuaLaTeX、latexmk、原ノ味フォント)、游ゴシック(図)。

```powershell
cd WH03B
uv sync
uv run python -X utf8 code/build_paper.py --all   # 計算 → 検査 → 図 → 数値の差し込み → PDF
```

計算から PDF まで約50秒。`--all` を外すと、保存済みの結果から PDF だけを作る。本文の主張は `build_paper.py` が結果と照合し、合わなければ止まる。
`uv run python -X utf8 code/verify_refs.py` は DOI の照合(要ネットワーク)。

`code/build_common.py` は WH03A と WH03B で同じ写し。4次元の共変密度(`local4d.py` と `fourd.py`)も同じ著者(AI)が同じ公式から書いたもので、互いに独立な検証とは数えない。
