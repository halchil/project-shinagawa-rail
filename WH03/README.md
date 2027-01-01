# WH-03 ワームホールの喉に物質源は必要か

Bakopoulos・Charmousis・Kanti の beyond Horndeski ワームホールについて、喉を含む領域で作用の一次変分が消えるかを検証した作業稿。査読は受けていない。

| ファイル | 内容 |
|---|---|
| `paper_ja.pdf` | 論文 |
| `paper_ja.tmpl.tex` | 原稿。**編集するのはこのファイル**。`paper_ja.tex` は生成物 |
| `review_WH02.md` | WH-02 の主張ごとの判定と差し替え文 |
| `derivations/` | 規約、境界項の台帳、経路 A と B の対応表 |
| `code/` | `theory`(理論)、`pathA`(4次元直接変分)、`pathB`(縮約作用)、`derive`(閉形式)、`regular`(正則化)、`run`(全計算)、`compare`(WH-02 との照合)、`figures`、`build_paper`、`verify_refs` |
| `results/` | 残差、収束、照合の数値(JSON)、`literature.md`、`refs_check.csv`、`run_log.txt` |
| `tests/` | 検査11件 |

## 再現(Windows / PowerShell)

必要なもの:uv、TeX Live(LuaLaTeX、latexmk、原ノ味フォント)、游ゴシック(図)。Python の依存は `pyproject.toml` と `uv.lock` に固定。

```powershell
cd WH03
uv sync
uv run python -X utf8 code/build_paper.py --all   # 計算 → 図 → 検査 → 数値の差し込み → PDF
```

個別に実行する場合:

```powershell
uv run python -X utf8 code/run.py                 # 計算と図(8プロセス並列)
uv run python -X utf8 code/run.py --job momenta   # 一つだけ
uv run pytest -n 6
uv run python -X utf8 code/verify_refs.py         # 文献の DOI 照合(要ネットワーク)
```

`build_paper.py` は本文の主張を結果と照合し、合わなければ止まる。`compare.py` は `../WH02/results/C2.json` を読むだけで、WH-02 は変更しない。

## 独立性について

`results/independent_frozen.json` は、WH-02 の `code/` と `results/` を開く前に固定した計算結果のハッシュ。固定の前に読んだのは、指示書にある二つの数値(7.54M、−15.08M)と、WH-02 本文の命題の節、縮約作用の付録である。
