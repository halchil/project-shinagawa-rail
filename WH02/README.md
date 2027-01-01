# WH-02 光円錐の拡張・余剰次元の短絡・通過可能な喉の比較

未訪問の恒星系への初回到達を許す物理的条件を比べた作業稿と、検算コード。査読は受けていない。

| ファイル | 内容 |
|---|---|
| `paper_ja.pdf` | 論文 |
| `paper_ja.tmpl.tex` | 論文の原稿。**編集するのはこのファイル** |
| `paper_ja.tex`, `references.bib` | 生成物。直接編集しない |
| `review.md` | 自己査読、主張の分類、次の計算 |
| `code/` | 導出、数値計算、図、文献照合 |
| `tests/` | 検査 29 件 |
| `results/` | 数値表(CSV、JSON)、実行記録 `run_log.txt`、文献の照合結果と確認範囲 `refs_check.csv` |
| `figures/` | 図(PDF、PNG) |

## 再現手順

このディレクトリで実行する。必要なのは uv と、PDF 用の TeX Live(LuaLaTeX、latexmk、原ノ味フォント)。

```
uv sync
uv run python -X utf8 code/run_all.py          # 計算、図、検査(約1分)。--refs で文献の照合も行う(要ネットワーク)
uv run python -X utf8 code/build_paper.py      # 数値の差し込み、主張の照合、PDF
```

依存関係は `pyproject.toml` と `uv.lock` に固定した。親プロジェクトの環境は使わない。

## コード

| ファイル | 計算 |
|---|---|
| `model_a.py` | A:作用から二次作用、主部、応力、振幅、強結合尺度、静的電荷(A′) |
| `sim_a.py` | A:非線形方程式の1+1次元の時間発展、円柱の外側の場 |
| `model_b.py` | B:埋め込みから誘導計量、外曲率、接合応力。経路長の数値最小化 |
| `model_c.py` | C:場の方程式の残差、曲率、ANEC、摂動方程式、成長率、接合 |
| `model_c2.py` | C′:beyond Horndeski 解の縮約作用、残差、可逆性、喉の弱形式 |
| `compare.py` | 到着差、閾値、逐次建設 |

## 注意

- WH-01 の原稿は作業環境になく、指示書に引用された結果だけを使った。
- 本文の数値は `results/` から差し込む。モデルを変えたら `run_all.py`、`build_paper.py` の順に実行し直す。
