# WH-04B 薄殻を置かずにワームホールの喉を支える重力理論の逆構成

査読を受けていない作業稿。AI(Claude)が作成し、人による検証は済んでいない。

| ファイル | 内容 |
|---|---|
| `paper_ja.pdf` | 論文。1ページ目に答え、末尾に候補の判定表 |
| `summary_ja.md` | 要約 |
| `handoff_WH05.md` | 安定性の続きへの引き継ぎ |
| `references.md` | 文献の版、URL、読めた範囲 |
| `paper_ja.tmpl.tex` | 原稿。**編集するのはこのファイル**。`paper_ja.tex` は生成物 |
| `code/` | `bg`(計量の級数)、`models`(候補C、D)、`quad`(二次作用の導出)、`stability`(拘束の消去)、`lowfreq`(ℓ=0 のモード)、`checks`(検算)、`figures`、`build_paper` |
| `results/` | 数値(JSON)と `run_log.txt`。失敗例は `candD_3.json`(角度方向の不安定)、`candC.json`(ゴースト)、`lowfreq_*.json`(低周波の不安定) |
| `tests/` | 本文と別のパラメータでの検査 |

## 再現(Windows / PowerShell)
必要なもの:uv、TeX Live(LuaLaTeX、latexmk、原ノ味フォント)、游ゴシック(図)。

```powershell
cd WH04B
uv sync
uv run python -X utf8 code/build_paper.py --all   # 計算 → 図と検査 → 照合 → PDF
```

`--all` を外すと、保存済みの結果から照合と PDF の作成だけを行う。本文の主張は結果と照合し、合わなければ止まる。`checks.py wh03b` は `../WH03B/code/core.py` を読む(書き換えない)。

精度:背景は20、35、50桁、安定性は50桁、`lowfreq` と `variation` は倍精度。乱数の種は 20270101(`variation`)。
