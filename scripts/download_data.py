"""公開データを data/raw/ に取得する。  使い方: uv run python scripts/download_data.py [--force]"""
import sys

from shinagawa_rail.ingestion.download import SOURCES, fetch

failed = 0
for s in SOURCES:
    try:
        r = fetch(s, force="--force" in sys.argv)
        print(f"OK   {r['id']} {r['file']:45s} {r['bytes']:>12,d} B  {r['retrieved_at']}")
    except Exception as e:  # 1件の失敗で他の取得を止めない
        failed += 1
        print(f"FAIL {s['id']} {s['file']}: {e}")
sys.exit(1 if failed else 0)
