"""references.bib の DOI を Crossref で照合し、題名の一致を results/refs_check.csv に残す(要ネットワーク)。"""
import csv
import json
import pathlib
import re
import time
import urllib.parse
import urllib.request
from concurrent.futures import ThreadPoolExecutor

ROOT = pathlib.Path(__file__).resolve().parents[1]
# 確認範囲は人手ではなく、この研究で実際に開いた箇所を記す
SCOPE = {
    'bakopoulos2022': ('WH-03A と同じ資料', '付録A の理論関数', '出版版 PDF は未確認'),
    'pradhan2026': ('Crossref に登録された要旨のみ', '先行研究としての言及', '本文未読'),
    'gleyzes2015': ('arXiv:1404.6495 の PDF のうち式(7)-(9),(14)-(16) とその前後', 'φ 一定面による分解の構造', '他の節は読んでいない。係数は本稿の導出と数値で確認'),
}


def one(e):
    k, b = e
    doi = re.search(r"doi\s*=\s*\{([^}]*)\}", b)[1]
    t = re.search(r"title\s*=\s*\{(.*?)\},?\s*\n", b)[1]
    n = lambda s: re.sub(r"[^a-z0-9]", "", re.sub(r"<[^>]*>", "", s).lower())
    try:
        time.sleep(1.5)                                   # Crossref の回数制限(429)を避ける
        with urllib.request.urlopen("https://api.crossref.org/works/" + urllib.parse.quote(doi), timeout=30) as r:
            m = json.load(r)["message"]
        ok = n(m["title"][0])[:40] == n(t)[:40]
        got = (m["title"][0], (m.get("container-title") or [""])[0], m.get("volume", ""), m["issued"]["date-parts"][0][0])
    except Exception as x:
        return [k, doi, "取得失敗", str(x), "", "", "", *SCOPE.get(k, ("未記録", "", ""))]
    return [k, doi, "一致" if ok else "不一致", *got, *SCOPE.get(k, ("未記録", "", ""))]


if __name__ == "__main__":
    bib = (ROOT/"references.bib").read_text(encoding="utf8")
    es = re.findall(r"@\w+\{(\w+),(.*?)\n\}", bib, re.S)
    with ThreadPoolExecutor(1) as ex:
        rows = list(ex.map(one, es))
    with open(ROOT/"results/refs_check.csv", "w", newline="", encoding="utf-8-sig") as f:
        w = csv.writer(f)
        w.writerow(["key", "DOI", "題名照合", "Crossref 題名", "掲載", "巻", "年", "確認した範囲", "使った箇所", "未確認"])
        w.writerows(rows)
    for r in rows:
        print(r[:7])
