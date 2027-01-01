"""原著 Fig.5(b)(a) のベクトル曲線を読み、dφ/dr と dφ/dl のどちらが描かれているかを調べる。
引数に arXiv v2 ソースの images/ を渡すと results/fig5_sampled.csv を作り直す。なければ保存済みの標本を使う。"""
import csv
import json
import re
import sys

import numpy as np

from derive_paths import OUT

AL = (.02, .3, .7, 1., 3.)
GRID = np.array([-5, -2, -1, -.5, 0, .5, 1, 2, 5.])


def extract(folder):
    import pypdf
    def big(f, n):
        s = pypdf.PdfReader(f"{folder}/{f}").pages[0].get_contents().get_data().decode("latin1")
        ps = re.findall(r"((?:[-\d.]+\s+[-\d.]+\s+m\s+)(?:[-\d.]+\s+[-\d.]+\s+l\s+)+)", s)
        return [q for q in (np.array([float(x) for x in re.findall(r"-?\d+\.?\d*", p)]).reshape(-1, 2) for p in ps) if len(q) > n]
    rows = []
    # 目盛りの座標は図の軸の線分から読んだ
    for a, p, q in zip(AL, big("phi_first.pdf", 300), big("phi.pdf", 240)):
        d = np.interp(GRID, (p[:, 0] - 325.55)/24.094, -.05 - (p[:, 1] - 53.43)/247.26*.25)
        f = np.interp(GRID, (q[:, 0] - 321.05)/24.544, -(q[:, 1] - 157.5)/110.77*.4)
        rows += [dict(alpha_over_r02=a, l_over_r0=x, fig5b=round(y, 5), fig5a=round(z, 5)) for x, y, z in zip(GRID, d, f)]
    with open(OUT/"fig5_sampled.csv", "w", newline="", encoding="utf8") as g:
        c = csv.DictWriter(g, rows[0].keys())
        c.writeheader()
        c.writerows(rows)


def profile(a, l, lam=.2):
    """r0=1 の単位の dφ/dr。l は座標。"""
    r = np.sqrt(1 + l*l)
    S0 = 1 + 2*a*lam*(2 - lam)
    M = (S0**2 - 1)/8/a
    u = np.sqrt(1 + r*r/2/a*(1 - np.sqrt(1 + 8*a*M/r**3)))
    return (u - 1)/r/u, r


if __name__ == "__main__":
    if len(sys.argv) > 1:
        extract(sys.argv[1])
    rows = [{k: float(v) for k, v in r.items()} for r in csv.DictReader(open(OUT/"fig5_sampled.csv", encoding="utf8"))]
    out = []
    for a in AL:
        q = [r for r in rows if r["alpha_over_r02"] == a]
        l = np.array([r["l_over_r0"] for r in q])
        b, f = np.array([r["fig5b"] for r in q]), np.array([r["fig5a"] for r in q])
        fr, r_ = profile(a, l)
        dl = l/r_*fr
        out.append(dict(alpha=a, S0=1 + 2*a*.36, fig_at_0=b[4], dphidr_at_0=float(fr[4]), dphidl_at_0=0.0,
                        max_rel_dev_dphidr=float(np.max(abs(b/fr - 1))), max_abs_dev_dphidr=float(np.max(abs(b - fr))),
                        max_abs_dev_dphidl=float(np.max(abs(b - np.where(l < 0, -dl, dl)))), fig5a_oddness=float(np.max(abs(f + f[::-1]))),
                        fig5a_at_1=f[6]))
    (OUT/"fig5.json").write_text(json.dumps(out, indent=1), encoding="utf8")
    print(*out, sep="\n")
