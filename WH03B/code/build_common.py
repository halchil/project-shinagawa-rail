"""TeX への差し込みと PDF の検査(WH-03A/B で同じ内容の写し)。"""
import re
import shutil
import subprocess
import sys


def sci(x, n=1):
    m, e = f"{abs(x):.{n}e}".split("e")
    return rf"${'-' if x < 0 else ''}{m}\times10^{{{int(e)}}}$"


def up(x):
    """上界:10 の冪に切り上げる。"""
    import math
    return rf"$10^{{{math.ceil(math.log10(abs(x)))}}}$"


def check(claims):
    bad = [k for k, ok in claims.items() if not ok]
    if bad:
        sys.exit("本文の主張と結果が合わない: " + ", ".join(bad))
    print(f"主張の照合 {len(claims)} 件: 一致")


def run_parallel(root, cmds, n=4):
    from concurrent.futures import ThreadPoolExecutor
    def one(c):
        r = subprocess.run([sys.executable, "-X", "utf8", *c], cwd=root, capture_output=True, text=True, encoding="utf8")
        return c, r.returncode, (r.stdout + r.stderr)[-1500:]
    with ThreadPoolExecutor(n) as ex:
        res = list(ex.map(one, cmds))
    with open(root/"results/run_log.txt", "a", encoding="utf8") as f:
        for c, rc, o in res:
            f.write(f"{' '.join(c)} -> {rc}\n" + (o + "\n" if rc or "pytest" in c else ""))
            print(" ".join(c), "->", rc)
            if rc:
                sys.exit(o)


def build(root, v):
    src = (root/"paper_ja.tmpl.tex").read_text(encoding="utf8")
    used = set(re.findall(r"\{\{(\w+)\}\}", src))
    if used != set(v):
        sys.exit(f"キーの不一致: 未定義 {used - set(v)}、未使用 {set(v) - used}")
    (root/"paper_ja.tex").write_text("% 生成物。編集は paper_ja.tmpl.tex\n" + re.sub(r"\{\{(\w+)\}\}", lambda m: v[m[1]], src), encoding="utf8")
    if "--no-pdf" in sys.argv:
        return
    if not shutil.which("latexmk"):
        sys.exit("latexmk がないので PDF は作っていない")
    r = subprocess.run(["latexmk", "-lualatex", "-interaction=nonstopmode", "-halt-on-error", "paper_ja.tex"], cwd=root, capture_output=True)
    log = (root/"paper_ja.log").read_text(encoding="utf8", errors="replace")
    bad = sorted(set(re.findall(r"(?:^! .*|LaTeX Warning: (?:Citation|Reference).*undefined.*|Overfull \\hbox.*|Missing character.*)", log, re.M)))
    print("latexmk", r.returncode, *bad, sep="\n  ")
    if r.returncode:
        print(log[-2500:])
        sys.exit(1)
    import pypdf
    d = pypdf.PdfReader(root/"paper_ja.pdf")
    t = "\n".join(p.extract_text() for p in d.pages)
    msg = f"PDF {len(d.pages)} ページ、未解決 {len(re.findall(r'[?][?]|{{', t))}、置換文字 {t.count(chr(0xfffd))}、Overfull {sum('Overfull' in b for b in bad)}"
    print(msg)
    with open(root/"results/run_log.txt", "a", encoding="utf8") as f:
        f.write(msg + "\n")
    subprocess.run(["latexmk", "-c", "paper_ja.tex"], cwd=root, capture_output=True)
    (root/"paper_ja.bbl").unlink(missing_ok=True)
