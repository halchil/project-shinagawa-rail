# 実験

`uv run python experiments/run.py [EXP-xxx ...]`。各関数 `exp001`–`exp010` が1実験に対応し、`results/EXP-xxx/` に CSV、`summary.json`、`run.json`(設定・データのハッシュ、環境、シード)を書く。一覧は論文 表7.1。

第001論文は `uv run python experiments/run_multicell.py [EXP-1xx ...]`(EXP-101〜113)。最も長い EXP-103 と EXP-104 は並列3で各5〜8分かかる。使う並列数は環境変数 `MCC_WORKERS` で変えられる。EXP-110 は EXP-003 と EXP-006 の結果を読む。
