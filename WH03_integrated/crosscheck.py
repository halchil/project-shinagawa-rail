"""WH-03、WH-03A、WH-03B の結果を読み比べる。計算はせず、保存された数値だけを使う。結果は crosscheck.json。"""
import csv
import json
import pathlib

R = pathlib.Path(__file__).resolve().parents[1]
J = lambda p: json.loads((R/p).read_text(encoding="utf8"))
rows = []


def cmp(name, a, b, tol, src):
    rows.append(dict(項目=name, 値1=a, 値2=b, 差=abs(a - b), 許容=tol, 一致=abs(a - b) <= tol, 出所=src))


A, B = J("WH03A/results/throat.json"), J("WH03B/results/lapse.json")["rows"]
f = lambda x: float(x)
scan = {(r["alpha"], r["lam"]): r for r in J("WH03/results/momenta.json")["scan"]}
for r in A:
    k = (f(r["alpha"]), f(r["lam"]))
    if r["side"] == "right":
        b = next(q for q in B if (f(q["alpha"]), f(q["lam"])) == k and q["s"] == .1 and q["L"] == 1)
        cmp(f"P_N α={k[0]:g} λ={k[1]:g}: A の境界項と B の有限作用差", r["P_N"], -b["quotient"]/2, 1e-9, "A throat / B lapse")
        if k in scan:
            cmp(f"P_N α={k[0]:g} λ={k[1]:g}: A と WH-03", r["P_N"], scan[k]["P_N"], 1e-9, "A throat / WH03 momenta")
            cmp(f"P_R α={k[0]:g} λ={k[1]:g}: A と WH-03", r["P_R"], scan[k]["P_R"], 1e-9, "A throat / WH03 momenta")
D = {r["name"]: r for r in J("WH03B/results/directions.json")["rows"]}
base = next(r for r in A if r["side"] == "right" and r["alpha"] == "0.3" and r["lam"] == "0.4")
cmp("P_R 基準値: A の境界項と B の有限作用差", base["P_R"], -D["R 値(傾き0)"]["D"]/2, 1e-9, "A throat / B directions")
cmp("P_φ 基準値(E1): A と B", base["P_phi"], -D["φ 値(傾き0)"]["D"]/2, 1e-3, "A throat / B directions")
lk = J("WH03/results/momenta.json")["log_kernel"][-1]["l_d2L_dR1dR1"]
cmp("log 係数 2C: B の閉形式と WH-03", J("WH03B/results/limits.json")["twoC"], lk, 1e-3, "B limits / WH03 momenta")
cmp("正則化 III: B と WH-03", J("WH03B/results/limits.json")["III"][-1]["value"],
    next(r for r in J("WH03/results/regular_III.json") if (r["var"], r["test"], r["eps"], r["L"]) == ("N", "poly-even", 1e-5, 1.0))["value"], 1e-4, "B limits / WH03 regular_III")
g = lambda c: float(next(r for r in csv.DictReader(open(R/"WH03A/results/residual_dps90.csv", encoding="utf8"))
                         if r["alpha"] == "0.3" and r["lam"] == "0.4" and r["case"] == c and r["eq"] == "N" and abs(float(r["l"])) == .5)["residual"])
o = float(next(r for r in J("WH03/results/residual80.json") if (r["case"], r["point"], r["eq"]) == ("odd_left", "l=0.5", "N"))["abs"])
cmp("E2 の残差 ℓ=−0.5M: A の閉形式と WH-03 の数値", g("E2_left"), o, 1e-6, "A residual / WH03 residual80")
out = pathlib.Path(__file__).resolve().parent/"crosscheck.json"
out.write_text(json.dumps(rows, indent=1, ensure_ascii=False), encoding="utf8")
for r in rows:
    print("一致" if r["一致"] else "不一致", r["項目"], r["値1"], r["値2"], f"{r['差']:.1e}")
raise SystemExit(0 if all(r["一致"] for r in rows) else 1)
