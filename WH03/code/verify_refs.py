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
    "bakopoulos2022": ("arXiv v1, v2 の TeX ソース。v2 は全文、v1 は主要式と付録Aの差分", "式(2.8), (2.13)-(2.21), 第3-4節, 付録A,B", "出版版 PDF は未確認"),
    "babichev2022": ("arXiv 版 TeX ソースのうち第III節(ディスフォーマル変換と喉)、結論、付録B", "p.10-11 の条件3と脚注、p.18-19 の付録B", "他の節は一部だけ。出版版 PDF は未確認"),
    "padilla2012": ("arXiv 版 TeX ソースの要旨、序論、第II節(方法)、Outlook", "作用、境界項 B の規約、接合条件の一般形", "第III節の結果の式は追っていない"),
    "bakopoulos2022b": ("arXiv 版 PDF を語句検索(throat, matter)", "喉の節", "通読していない"),
    "mironov2022": ("arXiv 版 PDF を語句検索(throat, F4)", "作用の定義と喉の記述", "通読していない"),
    "chatzifotis2021": ("arXiv 版 PDF を語句検索", "喉の節", "通読していない"),
    "aviles2020": ("書誌と検索抜粋のみ", "", "本文未読"),
    "rosa2024": ("書誌と検索抜粋のみ(PDF は取得)", "", "本文未読"),
    "israel1966": ("書誌のみ", "", "本文未読。薄殻の値は一般相対論の対照計算で再導出した"),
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
