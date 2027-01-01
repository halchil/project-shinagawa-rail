# 文献レビュー

文献ごとの要約は [catalog.csv](../catalog.csv)、領域別の整理は [research_gaps.md](../research_gaps.md) にある。全文を確認した文献ができた時点で、この場所に `Lxxx.md` として個別レビューを追加する(現在0件)。

**照合の記録**: 初回の候補75件のうち、推測したDOIが存在しなかったもの1件、無関係な論文に解決したもの4件を発見し、書誌検索で特定した文献に置き換えた。原因は記憶に基づくDOIの記入である。以後、照合前のDOIは引用しない。

手順: `candidates.txt` に追記 → `scripts/verify_literature.py` → 抄録を読んで `notes.tsv` に記入 → `scripts/build_literature.py`。
