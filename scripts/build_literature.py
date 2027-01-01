"""data/interim/literature_raw.json と literature/notes.tsv から catalog.csv と references.bib を生成する。

使い方: uv run python scripts/build_literature.py
原文確認状況: abstract_read=抄録を読んだ / metadata_only=DOIの実在と書誌のみ確認。
fulltext_partial=本文の一部を読んだ(範囲は literature/fulltext.tsv)。全文を通読した文献は現時点で0件である。
第000論文の references.bib は v0.1 凍結時の文献(L001–L081)だけを出力し、第001論文用には全件を出力する。
"""
import csv
import json
import re
import sys

from shinagawa_rail.paths import PAPER, ROOT

sys.stdout.reconfigure(encoding="utf-8")
raw = json.loads((ROOT / "data/interim/literature_raw.json").read_text(encoding="utf-8"))
notes = {}
for line in (ROOT / "literature/notes.tsv").read_text(encoding="utf-8").splitlines()[1:]:
    if line.strip():
        k, *v = line.split("\t")
        notes[k] = v
cols = ["id", "title", "authors", "year", "container", "doi", "url", "area", "purpose", "data", "method", "model",
        "key_result", "limitation", "use_here", "difference", "verification"]


def tex(s):
    return re.sub(r"([&%#_])", r"\\\1", str(s))


# Crossref に著者欄がない文献の補完(出典: OpenAlex, 2026-12-31 照会)
AUTHORS = {"L037": ["Acemoglu, Daron", "Carvalho, Vasco M.", "Ozdaglar, Asuman", "Tahbaz-Salehi, Alireza"]}
# OpenAlex の「抄録」が抄録ではないもの(サイトの断片、目次、出版社の宣伝文)。書誌のみの扱いにする
NOT_ABSTRACT = {"L132", "L141", "L142"}
full = {x.split("\t")[0] for x in (ROOT / "literature/fulltext.tsv").read_text(encoding="utf-8").splitlines()[1:] if x.strip()}
bib, rows = [], []
for r in raw:
    if not r["ok"]:
        continue
    r["authors"] = AUTHORS.get(r["id"], r["authors"])
    n = notes.get(r["id"], [""] * 8)
    assert len(n) == 8, (r["id"], len(n))
    status = "fulltext_partial" if r["id"] in full else "abstract_read" if r.get("abstract") and r["id"] not in NOT_ABSTRACT else "metadata_only"
    rows.append([r["id"], r["title"], "; ".join(r["authors"]), r["year"], r["container"], r["doi"],
                 f"https://doi.org/{r['doi']}", r["area"], *n, status])
    kind = {"book": "book", "monograph": "book", "edited-book": "book", "book-chapter": "incollection",
            "proceedings-article": "inproceedings"}.get(r["type"], "article")
    f = {"title": "{" + tex(r["title"]) + "}", "author": " and ".join(tex(a) for a in r["authors"]) or "{Anonymous}",
         "year": r["year"], "doi": r["doi"]}
    if kind == "article":
        f |= {"journal": tex(r["container"]), "volume": r.get("volume"), "number": r.get("issue"), "pages": r.get("page")}
    elif kind == "book":
        f |= {"publisher": tex(r["publisher"])}
    else:
        f |= {"booktitle": tex(r["container"]), "publisher": tex(r["publisher"]), "pages": r.get("page")}
    bib.append(f"@{kind}{{{r['id']},\n" + ",\n".join(f"  {k} = {{{v}}}" for k, v in f.items() if v) + "\n}\n")
with (ROOT / "literature/catalog.csv").open("w", encoding="utf-8", newline="") as h:
    csv.writer(h).writerows([cols, *rows])
extra = (ROOT / "literature/extra.bib").read_text(encoding="utf-8")
for d, b in ((PAPER, bib[:81]), (ROOT / "papers/001_multicellular_civilization", bib)):
    d.mkdir(parents=True, exist_ok=True)
    (d / "references.bib").write_text("% 自動生成: scripts/build_literature.py\n" + "\n".join(b) + "\n" + extra, encoding="utf-8")
print(len(rows), "件 / 抄録確認", sum(r[-1] == "abstract_read" for r in rows), "/ 本文一部", sum(r[-1] == "fulltext_partial" for r in rows), "/ 書誌のみ", sum(r[-1] == "metadata_only" for r in rows),
      "/ 注記あり", sum(bool(notes.get(r[0])) for r in rows))
