"""独立計算の固定後に WH-02 の保存結果(読み取りのみ)と照合する。"""
import json
import pathlib

RES = pathlib.Path(__file__).resolve().parents[1]/"results"
W2 = RES.parents[1]/"WH02/results/C2.json"


def main():
    J = lambda n: json.loads((RES/f"{n}.json").read_text(encoding="utf8"))
    lim = [r for r in J("momenta")["limit"] if r["case"] == "even+" and r["l"] == 1e-6][0]
    wk = [r for r in J("regular_II") if r["var"] == "N" and r["test"] == "poly-even" and r["eps"] == 1e-5][0]["value"]
    wr = [r for r in J("regular_II") if r["var"] == "R" and r["test"] == "poly-even" and r["eps"] == 1e-5][0]["value"]
    of = J("offshell")
    if not W2.exists():
        return "WH-02 の結果がないので照合は未実施"
    w = json.loads(W2.read_text(encoding="utf8"))
    rows = [("P_N(0+)", w["pi_N"], lim["P_N"], "同じ量。どちらも変換後の作用"),
            ("P_R(0+)", w["pi_c"], lim["P_R"], "WH-02 の表にはあるが本文では使われていない"),
            ("一次変分 δN(0)=1", w["weak"], wk, "WH-02 は l=0 で滑らかな作用の直接積分、ここは正則化 II の極限"),
            ("一次変分 δR(0)=1", None, wr, "WH-02 では未計算"),
            ("σ r0² κ=-P_N", w["sigma_hat"], -lim["P_N"]/3.0623020702746073**2, "単位 1/(κM)"),
            ("種の作用への代入の P_N", None, of["P_N_seed"], "WH-02 の証明の文面が指す量。上の P_N と一致しない"),
            ("r*/r0", w["rs_ratio"], [r for r in J("momenta")["scan"] if r["alpha"] == .3 and r["lam"] == .4][0]["rstar_over_r0"], "")]
    out = [dict(quantity=a, WH02=b, WH03=c, diff=None if b is None else c - b, note=n) for a, b, c, n in rows]
    (RES/"compare_WH02.json").write_text(json.dumps(out, indent=1, ensure_ascii=False), encoding="utf8")
    return "WH-02 との照合: " + "; ".join(f"{r['quantity']} 差 {r['diff']:.1e}" for r in out if r["diff"] is not None)


if __name__ == "__main__":
    print(main())
