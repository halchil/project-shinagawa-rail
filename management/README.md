# 研究管理

論文、仮説、パラメータ、アルゴリズム、データ、実験、文献、依存関係、課題を一つの正本から管理する。

## 正本と生成物

| 管理対象 | 正本(ここを編集する) |
|---|---|
| 論文、アルゴリズム、実験の目的、課題、変更履歴 | `management/research_registry.yaml` |
| パラメータの値・範囲・根拠区分 | `configs/parameters.yaml`, `configs/multicell.yaml` |
| 第001論文の仮説と判定基準 | `configs/hypotheses_001.yaml`(判定は論文生成時に計算) |
| 文献 | `literature/candidates.txt`, `notes.tsv`, `fulltext.tsv` |
| データ | `data/data_catalog.csv` |
| 実験の実行記録 | `results/EXP-xxx/run.json` |

`management/*.csv`、`research_management.xlsx`、`dashboard/data.js`、`reports/{status,paper_id_mapping}.md`、`papers/index.md` は**生成物**で、編集しても次の生成で上書きされる。Excel への直接の書き込みも残らない。

## 使い方

```powershell
$env:PYTHONUTF8 = "1"
uv run python scripts/build_management.py   # IDの重複と参照切れがあれば停止する
uv run python scripts/run_checks.py         # 全検査。結果は reports/test_report.md
```

ダッシュボードは `management/dashboard/index.html` をブラウザで開く。サーバーは要らない。

## 論文を1本追加する

1. `research_registry.yaml` の `papers` に、使われていない番号で項目を加える。番号は再利用しない。
2. 検証するパラメータがあれば `parameter_links` の `verify_by` を変える。
3. 原稿は `papers/<番号>_<名前>/sections/*.md` に書き、`dir` を設定する。
4. `build_management.py` を実行する。

## 進捗率と根拠区分

進捗率は、原稿、実験、自動テスト、PDF、文献確認(抄録8割、本文5割)、実データによる妥当性確認、独立した査読の8項目のうち、満たしたものの割合である。成果物の有無から計算し、手では入力しない。

根拠区分は A 実データ、B 確認済み文献・公的資料、C 仮定、D 導出、E 実験による推定、F 未確認情報。第000論文の旧区分Bのうち、原文を確認していないものは F に読み替えた。`configs/parameters.yaml` の値と旧区分は変えていない。

## Vercel で公開する場合(未実施)

`vercel.json` に、`/` からダッシュボードへの転送だけを設定した。**公開は行っていない。** 公開するとリポジトリの原稿、結果、課題がすべて見えるため、事前に公開範囲を決める必要がある。
