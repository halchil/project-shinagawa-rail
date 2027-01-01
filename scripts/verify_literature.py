"""候補 DOI を Crossref / OpenAlex に照会し、書誌情報と抄録を取得する。

DOI が解決しない候補は catalog に入れない(不存在文献の混入防止)。
使い方: uv run python scripts/verify_literature.py  → data/interim/literature_raw.json
"""
import html
import json
import re
import sys
import time
import urllib.parse
import urllib.request

from shinagawa_rail.paths import ROOT

UA = {"User-Agent": "python-urllib literature-metadata-check"}


def get(url):
    for k in range(3):
        try:
            with urllib.request.urlopen(urllib.request.Request(url, headers=UA), timeout=40) as r:
                return json.loads(r.read())
        except Exception as e:
            err = e
            if "404" in str(e):
                break
            time.sleep(2 * (k + 1))
    return {"_error": str(err)}


sys.stdout.reconfigure(encoding="utf-8")
out = []
prev_path = ROOT / "data/interim/literature_raw.json"
prev = {r["doi"]: r for r in json.loads(prev_path.read_text(encoding="utf-8"))} if prev_path.exists() else {}
for line in (ROOT / "literature/candidates.txt").read_text(encoding="utf-8").splitlines():
    if not line.strip():
        continue
    lid, doi, area = line.split("|")
    if prev.get(doi, {}).get("ok"):  # 取得済みは再照会しない
        out.append(prev[doi] | {"id": lid, "area": area})
        continue
    q = urllib.parse.quote(doi, safe="/")
    cr = get(f"https://api.crossref.org/works/{q}")
    rec = {"id": lid, "doi": doi, "area": area, "ok": "message" in cr, "error": cr.get("_error")}
    if rec["ok"]:
        m = cr["message"]
        rec |= {
            "title": html.unescape(re.sub(r"<[^>]+>", "", " ".join((m.get("title") or [""])[0].split()))),
            "authors": [f"{a.get('family', a.get('name', ''))}, {a.get('given', '')}".strip(", ")
                        for a in (m.get("author") or m.get("editor") or [])],
            "year": (m.get("issued", {}).get("date-parts") or [[None]])[0][0],
            "container": html.unescape((m.get("container-title") or [m.get("publisher", "")])[0]),
            "volume": m.get("volume"), "issue": m.get("issue"),
            "page": m.get("page") or m.get("article-number"),
            "type": m.get("type"), "publisher": m.get("publisher"),
        }
        oa = get(f"https://api.openalex.org/works/doi:{q}?select=abstract_inverted_index,open_access")
        inv = oa.get("abstract_inverted_index") or {}
        pos = sorted((p, w) for w, ps in inv.items() for p in ps)
        rec["abstract"] = " ".join(w for _, w in pos)
        rec["oa_url"] = (oa.get("open_access") or {}).get("oa_url")
    out.append(rec)
    time.sleep(0.15)

p = ROOT / "data/interim/literature_raw.json"
p.parent.mkdir(parents=True, exist_ok=True)
p.write_text(json.dumps(out, ensure_ascii=False, indent=1), encoding="utf-8")
print(sum(r["ok"] for r in out), "/", len(out), "resolved")
for r in out:
    print(r["id"], "OK " if r["ok"] else "NG ", r.get("year"), (r.get("authors") or ["?"])[0], "|", r.get("title", r["error"])[:90], "| abs", len(r.get("abstract", "")))
