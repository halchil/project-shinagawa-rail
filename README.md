# project-shinagawa-rail

未来都市文明「シナガワレイル」がどのような条件で成立し、どのような条件で成立しないかを、公開データと数理モデルで調べる研究リポジトリです。構想の実現を主張するものではありません。

**現在の成果**: [第0論文(作業稿, PDF)](papers/000_minimum_viable_civilization/paper_ja.pdf) / [Markdown版](papers/000_minimum_viable_civilization/paper_ja.md) / [自己レビュー](docs/review.md)

**第001論文(作業稿, 査読前)**: [多細胞型文明における自律性と接続性の統合理論(PDF)](papers/001_multicellular_civilization/paper_ja.pdf) / [限界](papers/001_multicellular_civilization/limitations.md)

**研究管理**: [ダッシュボード](management/dashboard/index.html)(ブラウザで開く) / [Excel](management/research_management.xlsx) / [使い方](management/README.md) / [論文一覧](papers/index.md)

第000論文は全個別研究を統合する最終論文で、v0.1 を初期仮説として凍結しています。

## いま分かっていること(縮約モデル MVC-R1、査読前)

- 最小人口は、産業の不可分性と固定的な知識労働がなければゼロになる。数値はこの不可分性の測り方に支配される。
- 日本の2014年の消費水準を現代技術のまま閉鎖系で維持する場合、中央値パラメータでは労働がわずかに足りず成立しない。この判定は僅差で、頑健ではない。
- エネルギーが豊富になると、面積の制約は土地から排熱へ移る。
- 最小産業規模は既存統計から同定できず、最大の知識不足である。

技術パラメータ72個のうち59個は文献の裏付けがない仮定です。**特定の人口や面積を「シナガワレイルの必要規模」として引用しないでください。**

## 文明の分割と接続について(MCC-R1、合成ネットワーク、査読前)

- 費用を最小にする供給圏の人口は機能ごとに大きく違い、全機能を閉じる一つの最適な単位は見つからない。
- 分割は最悪の事態の確率を下げるが、平均的な損失は減らさない。
- モジュール型が統合型と独立型の両方に勝つという仮説は、指定した4種類の障害では支持されなかった。
- 分割が有利という結論は、規模の経済が有限の規模で尽きるという未検証の仮定に依存する。

## セットアップ (Windows 11 / PowerShell)

```powershell
winget install astral-sh.uv        # 未導入の場合
uv sync                            # Python環境と依存関係
$env:PYTHONUTF8 = "1"              # 日本語出力のため

uv run python scripts/download_data.py     # 約88 MB。data/raw/ に保存
uv run python scripts/preprocess.py
uv run pytest
uv run python experiments/run.py           # 全10実験(16スレッド機で1〜2分)
uv run python scripts/make_figures.py
uv run python scripts/build_paper.py       # pandoc と TeX Live (lualatex) が必要。--no-pdf で省略可

# 第001論文と研究管理
uv run python experiments/run_multicell.py # EXP-101〜113
uv run python scripts/make_figures_001.py
uv run python scripts/build_paper_001.py
uv run python scripts/build_management.py
uv run python scripts/run_checks.py        # 全検査(約1分)
```

`data/processed/` は同梱しているため、取得と前処理を省いてもテストと実験は動きます。

## 使用例

```python
from shinagawa_rail.optimization.mvc import build
s = build("S7", living_standard=1.0, automation=0.5).solve("P")
print(s.status, s.P, s.A, s.E)   # 百万人, 千km², GW
```

## 構成

| 場所 | 内容 |
|---|---|
| `papers/` | 第000論文、第001論文(原稿は `sections/`)と個別研究51件の暫定案 |
| `management/` | 論文・仮説・パラメータ・課題などの管理。正本は `research_registry.yaml` |
| `docs/` | 研究課題、仮定、変数、用語、方法、未解決課題、レビュー |
| `configs/` | パラメータ(根拠区分つき)とシナリオ |
| `src/shinagawa_rail/` | 共通実装 |
| `algorithms/` | 各手法の数理解説と使用例 |
| `experiments/`, `results/` | 実験の実行と結果(実験IDで対応) |
| `literature/` | DOI照合済みの文献154件と研究の空白 |
| `data/` | データカタログ、来歴、加工済みデータ |
| `logs/` | 研究ログ、意思決定、限界 |

データの出典とライセンスは [data/data_catalog.csv](data/data_catalog.csv) にあります(WIOD、World Bank WDI、いずれもCC BY 4.0)。本リポジトリ自体のライセンスは未定です。
