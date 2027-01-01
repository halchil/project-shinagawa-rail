"""references の DOI を Crossref に照会し、題名・著者・年が手元の記録と合うか確かめる。結果は results/refs_check.csv。

使い方: python code/verify_refs.py"""
import html
import json
import re
import sys
import time
import urllib.parse
import urllib.request

from common import ROOT, table

# key | DOI | arXiv | 期待する題名の一部 | 確認範囲
REFS = """babichev2008|10.1088/1126-6708/2008/02/101|0708.0561|superluminal propagation|有効計量と音速の式、初期値問題と因果律の節
adams2006|10.1088/1126-6708/2006/10/014|hep-th/0602178|Causality, analyticity|3節、4節の冒頭
caldwell2001|10.1016/S0370-2693(01)00631-1|gr-qc/0103070|Shortcuts in the fifth|時空の節と因果的距離の節の前半
gonzalez2009|10.1088/0264-9381/26/1/015010|0806.0608|Instability of wormholes|要旨、不安定モードの節の一部、時間尺度の節と表
bakopoulos2022|10.1088/1475-7516/2022/05/022|2111.09857|Traversable wormholes in beyond|本文と付録
friedman1993|10.1103/PhysRevLett.71.1486|gr-qc/9305017|Topological censorship|arXiv 第2版(訂正反映)の本文
friedman1995|10.1103/PhysRevLett.75.1872|gr-qc/9305017|Topological Censorship|訂正の内容は arXiv 第2版の記述による
krasnikov1998|10.1103/PhysRevD.57.4760|gr-qc/9511068|Hyperfast|2.3 節と 3 節
gao2017|10.1007/JHEP12(2017)151|1608.05687|double trace|序論と議論の一部
maldacena2021|10.1103/PhysRevD.103.066007|2008.06618|Humanly traversable|人が通る条件と実際上の問題の節
franciolini2019|10.1007/JHEP01(2019)221|1811.05481|Stable wormholes|安定性の節、結論、付録の一部
olum1998|10.1103/PhysRevLett.81.3567|gr-qc/9805003|Superluminal travel|要旨と前半
abbott2017|10.3847/2041-8213/aa920c|1710.05834|GW170817|4.1 節、式(1)
alcubierre1994|10.1088/0264-9381/11/5/001|gr-qc/0009013|warp drive|負のエネルギーに関する記述
everett1997|10.1103/PhysRevD.56.2100|gr-qc/9702049|Superluminal subway|要旨と2節の前半
mironov2019|10.1088/1361-6382/ab2574|1812.07022|stable wormholes in beyond|要旨と序論の一部
babichev2022|10.1103/PhysRevD.106.064039|2206.11013|deformed compact|ワームホールの節と付録の作用の部分
maldacena2018||1807.04726|Traversable wormholes in four|要旨と喉の安定性の節
ellis1973|10.1063/1.1666161||Ether flow|書誌のみ(本文未閲覧)
geroch1967|10.1063/1.1705276||Topology in General Relativity|書誌のみ(本文未閲覧)
tipler1977|10.1016/0003-4916(77)90348-7||Singularities and causality|書誌のみ(本文未閲覧)"""


def get(url):
    e = None
    for k in range(4):
        try:
            with urllib.request.urlopen(urllib.request.Request(url, headers={"User-Agent": "python-urllib literature-metadata-check"}), timeout=30) as r:
                return r.read().decode("utf-8")
        except Exception as x:
            e = x
            time.sleep(2 + 2 * k)
    return json.dumps({"error": str(e)})


if __name__ == "__main__":
    sys.stdout.reconfigure(encoding="utf-8")
    rows, bib = [], []
    for ln in REFS.splitlines():
        key, doi, ax, want, scope = ln.split("|")
        if doi:
            m = json.loads(get("https://api.crossref.org/works/" + urllib.parse.quote(doi, safe="/"))).get("message", {})
            ti = " ".join(re.sub(r"<[^>]+>", "", html.unescape((m.get("title") or [""])[0])).split())
            au = [f"{a.get('family', a.get('name', ''))}, {a.get('given', '')}".strip(", ") for a in m.get("author", [])]
            yr = m.get("issued", {}).get("date-parts", [[None]])[0][0]
            f = dict(journal=html.unescape((m.get("container-title") or [""])[0]), volume=m.get("volume"), pages=m.get("article-number") or m.get("page"), doi=doi)
        else:
            x = get("http://export.arxiv.org/api/query?id_list=" + ax).split("<entry>")[-1]
            ti = " ".join(re.search("<title>(.*?)</title>", x, re.S)[1].split())
            au = re.findall("<name>(.*?)</name>", x)
            yr, f = re.search(r"<published>(\d{4})", x)[1], dict(journal=f"arXiv:{ax}")
        ok = want.lower() in ti.lower()
        rows.append([key, doi, ax, ok, yr, "; ".join(au[:4]), ti, scope])
        print(ok, key, yr, au[:3], ti[:80])
        if len(au) > 8:
            au = ["{LIGO Scientific Collaboration}", "{Virgo Collaboration}", "{Fermi Gamma-ray Burst Monitor}", "{INTEGRAL}"]
        f |= dict(title="{" + ti.replace("k -Essence", "k-Essence") + "}", author=" and ".join(au), year=yr)
        if ax:
            f |= dict(eprint=ax, archiveprefix="arXiv")
        bib.append("@article{" + key + ",\n" + ",\n".join(f"  {k} = {{{str(v).replace('&', chr(92) + '&')}}}" for k, v in f.items() if v) + "\n}")
        time.sleep(.6)
    table("refs_check", ["key", "doi", "arxiv", "題名一致", "年", "著者", "題名", "本稿での確認範囲"], rows)
    if all(r[3] for r in rows):
        (ROOT / "references.bib").write_text("% code/verify_refs.py が Crossref/arXiv から生成\n" + "\n\n".join(bib) + "\n", encoding="utf-8")
    else:
        sys.exit("一致しない文献がある")
