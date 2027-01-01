"""数値実験の実行。  使い方: uv run python experiments/run.py [EXP-001 ...](省略時は全件)"""
from __future__ import annotations

import sys
import time

import numpy as np
import pandas as pd

from shinagawa_rail import config
from shinagawa_rail.analysis import network, uncertainty
from shinagawa_rail.analysis.record import save
from shinagawa_rail.models import food, heat, population
from shinagawa_rail.models.input_output import (
    coefficients,
    leontief_inverse,
    reproduction_matrix,
    spectral_radius,
    total_output,
)
from shinagawa_rail.models.materials import CRUST, depletion_time, rock_requirement
from shinagawa_rail.optimization.mvc import build, solve_lexicographic
from shinagawa_rail.paths import PROCESSED
from shinagawa_rail.preprocessing.aggregate import NAMES_JA, SECTORS, TRADABLE, load_economy, observed_scale
from shinagawa_rail.simulation import longrun

SEED = config.baseline()["seed"]
KANTO = config.baseline()["kanto_area_km2"] / 1e3


def critical_q(scenario, hi=4.0, tol=1e-3, **ov) -> float:
    """規模制約を除いた(κ→0, N_K→0)ときに実行可能な最大の生活水準 q*。規模をいくら拡大しても超えられない上限。"""
    lo = 0.0
    while hi - lo > tol:
        mid = (lo + hi) / 2
        ok = build(scenario, living_standard=mid, scale_multiplier=1e-9, knowledge_staff=0.0,
                   **ov).solve("P", {"P_fix": 1000.0}, relax=True).status == "optimal"
        lo, hi = (mid, hi) if ok else (lo, mid)
    return lo


def exp001():
    """日本2014年の産業連関分析(実データ)。"""
    t = np.load(PROCESSED / "wiod2014_JPN.npz")
    x, keep = t["x"], t["x"] > 0
    codes = t["codes"][keep]
    Zt = (t["Zd"] + t["Zm"])[np.ix_(keep, keep)]
    A, xk = coefficients(Zt, x[keep]), x[keep]
    Ad = coefficients(t["Zd"][np.ix_(keep, keep)], xk)
    F = (t["Fd"] + t["Fm"])[keep]
    L = leontief_inverse(A)
    x_aut = L @ F.sum(1)
    lab = t["emp"][keep] / xk
    back, fwd = L.sum(0) / L.sum(0).mean(), L.sum(1) / L.sum(1).mean()
    imp = (t["Zm"].sum(1) + t["Fm"].sum(1))[keep]
    sup = imp + xk - t["exp"][keep]
    e = load_economy()
    R = reproduction_matrix(e.A, e.k, e.delta, e.b)
    y14 = (e.x - e.exp + e.imp)                      # 国内総供給
    lab_pc = e.lab @ total_output(R, e.c)
    tab = pd.DataFrame(dict(code=codes, output=xk, autarky_output=x_aut, ratio=x_aut / xk, import_share=imp / sup,
                            employment_k=t["emp"][keep], autarky_employment_k=lab * x_aut, backward=back, forward=fwd))
    agg = pd.DataFrame(dict(sector=SECTORS, name=[NAMES_JA[s] for s in SECTORS], output_bn=e.x, export_bn=e.exp,
                            import_bn=e.imp, import_share=e.imp / y14, emp_m=e.emp, capital_coef=e.k,
                            labour_coef=e.lab, elec_gw=e.elec * e.x, fuel_gw=e.fuel * e.x, consumption_kusd=e.c))
    s = dict(rho_A_domestic=spectral_radius(Ad), rho_A_total=spectral_radius(A), rho_A_20=spectral_radius(e.A),
             rho_reproduction_20=spectral_radius(R), depreciation=e.delta, employment_actual_m=t["emp"].sum() / 1e3,
             employment_autarky_dta_m=float(lab @ x_aut) / 1e3, labour_per_capita_needed=lab_pc,
             labour_per_capita_supply=t["emp"].sum() / 1e3 / e.pop,
             labour_per_capita_supply_model_sectors=e.emp.sum() / e.pop,
             trade_goods_bn=dict(exp=e.exp.sum(), imp=e.imp.sum()), mining_import_share=float(
                 (t["Zm"].sum(1) + t["Fm"].sum(1))[list(t["codes"]).index("B")] /
                 (t["Zm"].sum(1) + t["Fm"].sum(1) + x - t["exp"])[list(t["codes"]).index("B")]),
             elec_total_gw=float((e.elec * e.x).sum() + e.elec_hh * e.pop),
             fuel_total_gw=float((e.fuel * e.x).sum() + e.fuel_hh * e.pop), feedstock_gw=float((e.feed * e.x).sum()))
    return "日本2014年の産業連関分析", s, {"sectors56": tab, "sectors21": agg}, {}, "実測(統計)"


def exp002():
    """43か国の国際比較(実データ)。"""
    d = pd.read_csv(PROCESSED / "country_sector.csv")
    g = d.groupby("iso").agg(output=("output_musd", "sum"), exp=("export_musd", "sum"), imp=("import_musd", "sum"),
                             pop=("population", "first")).dropna()
    g["import_share"] = g.imp / (g.imp + g.output - g.exp)
    lx, ly = np.log10(g["pop"] / 1e6), np.log10(g.import_share)
    b, a = np.polyfit(lx, ly, 1)
    rng = np.random.default_rng(SEED)
    bs = [np.polyfit(lx.iloc[i], ly.iloc[i], 1)[0] for i in rng.integers(0, len(g), (4000, len(g)))]
    # 一人当たり産出で調整した重回帰(豊かさの交絡の点検)
    X = np.column_stack([np.ones(len(g)), lx, np.log10(g.output / g["pop"])])
    coef, *_ = np.linalg.lstsq(X, ly, rcond=None)
    rows = []
    for th in (0.5, 0.6, 0.7, 0.8, 0.9):
        M, who = observed_scale(th)
        rows += [(th, s, NAMES_JA[s], M[SECTORS.index(s)], who[SECTORS.index(s)]) for s in TRADABLE]
    inv = {"C26": "ELEC"}
    el = d[d.code.isin(inv)].assign(share=lambda z: (z.output_musd - z.export_musd) /
                                    (z.output_musd - z.export_musd + z.import_musd))
    top = el.sort_values("share", ascending=False).iloc[0]
    s = dict(n=len(g), slope=b, intercept=a, r=float(np.corrcoef(lx, ly)[0, 1]),
             slope_ci95=list(np.percentile(bs, [2.5, 97.5])), slope_controlled=coef[1], income_coef=coef[2],
             min_import_share=g.import_share.min(), min_import_country=g.import_share.idxmin(),
             electronics_max_domestic_share=top.share, electronics_max_country=top.iso)
    return ("人口規模と輸入依存・部門規模の国際比較", s,
            {"countries": g.reset_index(), "observed_scale": pd.DataFrame(
                rows, columns=["threshold", "sector", "name", "min_output_bn", "country"])},
            {"bootstrap": 4000}, "実測(統計)")


def exp003():
    """シナリオ比較。"""
    rows, bind, comp = [], {}, []
    for q in (1.0, 0.7):
        for sc, spec in config.scenarios().items():
            m = build(sc, living_standard=q)
            s = solve_lexicographic(m, ("P", "A", "E"))
            r = dict(scenario=sc, name=spec["name"], q=q, status=s.status, P_m=s.P, A_kkm2=s.A, E_gw=s.E, D=s.D)
            if s.status == "optimal":
                d = s.detail
                r |= dict(area_per_capita_m2=s.A / s.P * 1e3, power_per_capita_kw=s.E / s.P, fusion_units=d["nf"],
                          vf_share=d["Pv"] / s.P, rock_t_pc=d["R"] / s.P * 1e3, made=int(round(s.make[:8].sum())),
                          idle_scale=",".join(k for k, x, c in zip(SECTORS, s.x, s.cap, strict=True) if c > 1.12 * x + 1e-6))
                bind[f"{sc}@{q}"] = [b for b in d["binding"] if b in ("land", "heat", "water", "labour", "knowledge",
                                                                     "import_cap", "fusion_peak")]
                comp += [(sc, q, "minP", *t) for t in m.breakdown(s)]
                a = m.solve("A")
                comp += [(sc, q, "minA", *t) for t in m.breakdown(a)]
                r |= dict(minA_kkm2=a.A, P_at_minA=a.P)
                en = m.solve("E")
                r |= dict(minE_gw=en.E, P_at_minE=en.P)
            rows.append(r)
    crit = pd.DataFrame([(sc, critical_q(sc)) for sc in config.scenarios() if sc != "S0"],
                        columns=["scenario", "q_critical"])
    return ("比較シナリオ S0-S8", {"binding": bind, "q_critical": dict(crit.values), "kanto_kkm2": KANTO},
            {"scenarios": pd.DataFrame(rows), "critical_q": crit,
             "composition": pd.DataFrame(comp, columns=["scenario", "q", "objective", "kind", "item", "value"])}, {"objective": "辞書式 P→A→E"}, "仮定+実測係数")


def exp004():
    """パレートフロント (ε制約法)。"""
    f1 = []
    for sc in ("S7", "S8b"):
        m = build(sc)
        a0 = m.solve("A")
        pa = solve_lexicographic(m, ("P", "E", "A"))
        for cap in np.geomspace(max(a0.A, 1e-3) * 1.0005, max(pa.A, a0.A * 1.01) * 1.1, 14):
            for obj in ("P", "E"):
                s = m.solve(obj, {"A": cap})
                if s.status == "optimal":
                    f1.append((sc, obj, cap, s.P, s.A, s.E, s.detail["Pv"] / s.P))
    f2 = []
    for q in (1.0, 0.7):
        for d in (0.0, 0.01, 0.02, 0.05, 0.1, 0.15, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8):
            m = build("S1", living_standard=q, goods_cap=d)
            s = m.solve("P")
            made = ",".join(k for k, z in zip(SECTORS, s.make, strict=True) if k in TRADABLE and z > .5) if s.P == s.P else ""
            f2.append((q, d, s.P, s.D, made))
    return ("パレートフロント: 面積-エネルギー-人口, 外部依存-人口", {}, {
        "area_energy": pd.DataFrame(f1, columns=["scenario", "objective", "A_cap", "P_m", "A_kkm2", "E_gw", "vf_share"]),
        "dependence_population": pd.DataFrame(f2, columns=["q", "import_cap", "P_m", "D", "made"])},
        {"method": "epsilon-constraint"}, "仮定+実測係数")


def exp005():
    """一因子掃引と関東面積での成立領域。"""
    pm = uncertainty.pmap_population
    k1 = [(q, a) for q in (0.7, 1.0, 1.2) for a in np.linspace(0, 0.9, 19)]
    k2 = [(a, q) for a in (0.0, 0.3, 0.6) for q in np.linspace(0.3, 1.5, 49)]
    k3 = [(sc, q, k) for sc, q in (("S1", 0.7), ("S7", 1.0)) for k in np.geomspace(0.03, 10, 16)]
    k4 = [(sc, a, q) for sc in ("S1", "S3", "S7") for a in np.linspace(0, 0.9, 13) for q in np.linspace(0.4, 1.6, 13)]
    v = pm([("S1", dict(living_standard=q, automation=a), None) for q, a in k1]
           + [("S1", dict(living_standard=q, automation=a), None) for a, q in k2]
           + [(sc, dict(living_standard=q, scale_multiplier=k), None) for sc, q, k in k3]
           + [(sc, dict(automation=a, living_standard=q), lim) for lim in (None, {"A": KANTO}) for sc, a, q in k4])
    it = iter(v)
    auto, qs, kap = [[(*k, next(it)) for k in ks] for ks in (k1, k2, k3)]
    free, kanto = [next(it) for _ in k4], [next(it) for _ in k4]
    reg = [(*k, a, b) for k, a, b in zip(k4, free, kanto, strict=True)]
    # エネルギー供給上限と必要面積(人口固定 1000万人, 統合技術)
    ea = []
    for sc in ("S7",):
        for lam, dT in (("dT=1K", 1.0), ("dT=0.3K", 0.3)):
            m = build(sc, heat_dT=dT)
            e0 = m.solve("E", {"P_fix": 10.0})
            for cap in np.geomspace(e0.E * 1.0001, e0.E * 4, 22):
                s = m.solve("A", {"P_fix": 10.0, "E": cap})
                ea.append((lam, cap / 10, s.A / 10 * 1e3, s.detail["Pv"] / 10, s.detail["Gf"] / max(s.E, 1e-9),
                           "heat" in s.detail["binding"]))
    qc = [(a, critical_q("S1", automation=a, tol=5e-3)) for a in np.linspace(0, 0.9, 10)]
    # 面積を支配する制約の切り分け: 灌漑強度の掃引
    irr = []
    for sc, q in (("S1", 0.7), ("S7", 1.0)):
        for w in np.linspace(0, 1.3, 14):
            s = solve_lexicographic(build(sc, living_standard=q, irrigation=w), ("P", "A"))
            irr.append((sc, q, w, s.A / s.P * 1e3, "water" in s.detail["binding"], "land" in s.detail["binding"]))
    # 関東地方の面積で維持できる人口の下限と上限
    kr = []
    for sc, q in (("S1", 0.7), ("S1", 0.9), ("S3", 0.9), ("S2", 1.0), ("S7", 1.0), ("S8b", 1.0)):
        for w in (0.9, 0.3):
            m = build(sc, living_standard=q, irrigation=w)
            lo, hi = m.solve("P", {"A": KANTO}), m.solve("maxP", {"A": KANTO})
            kr.append((sc, q, w, lo.status, lo.P, hi.P, hi.E, hi.detail["Pv"] / hi.P if hi.status == "optimal" else np.nan,
                       ",".join(b for b in hi.detail.get("binding", []) if b in ("water", "land", "heat"))))
    # 最小規模の基準(国内供給率の閾値)への依存
    from dataclasses import replace
    thr = []
    for th in (0.5, 0.6, 0.7, 0.8):
        M, _ = observed_scale(th)
        for sc, q in (("S1", 0.7), ("S7", 1.0)):
            ok = bool(np.isfinite(M).all())
            thr.append((th, sc, q, ok, build(sc, eco=replace(load_economy(), M=M), living_standard=q).solve("P").P if ok else np.nan))
    return ("一因子掃引と成立可能領域", {}, {
        "threshold": pd.DataFrame(thr, columns=["threshold", "scenario", "q", "scale_observed", "P_m"]),
        "irrigation": pd.DataFrame(irr, columns=["scenario", "q", "irrigation_m", "area_m2_pc", "water_binding", "land_binding"]),
        "kanto_range": pd.DataFrame(kr, columns=["scenario", "q", "irrigation_m", "status", "P_min_m", "P_max_m",
                                                 "E_gw_at_max", "vf_share_at_max", "area_constraint"]),
        "automation": pd.DataFrame(auto, columns=["q", "automation", "P_m"]),
        "living_standard": pd.DataFrame(qs, columns=["automation", "q", "P_m"]),
        "scale": pd.DataFrame(kap, columns=["scenario", "q", "kappa", "P_m"]),
        "energy_area": pd.DataFrame(ea, columns=["case", "power_kw_pc", "area_m2_pc", "vf_share", "fusion_share", "heat_binding"]),
        "kanto_region": pd.DataFrame(reg, columns=["scenario", "automation", "q", "P_m", "P_kanto_m"]),
        "q_critical": pd.DataFrame(qc, columns=["automation", "q_star"])}, {}, "仮定+実測係数")


MC_NAMES = [k for k in config.parameter_table() if k not in ("living_standard", "stacking", "automation")]
S7R = dict(automation=(0.3, 0.9), stacking=(1.5, 10), recycle_fe=(.7, .95), recycle_cu=(.7, .95), recycle_al=(.7, .95),
           recycle_p=(.5, .9), recycle_ag=(.7, .95), water_reuse=(.4, .9))


def exp006():
    """モンテカルロ(ラテン超方格)。"""
    n, rows, quant, rank = 1500, [], [], []
    for sc, q in (("S1", 1.0), ("S1", 0.7), ("S7", 1.0), ("S8b", 1.0)):
        names = MC_NAMES + (["automation", "stacking"] if sc != "S1" else [])
        rg = S7R if sc != "S1" else {}
        U = uncertainty.sample(n, len(names), SEED)
        X = uncertainty.scale(U, names, rg)
        Y = uncertainty.evaluate(sc, names + ["living_standard"], np.column_stack([X, np.full(n, q)]))
        ok, bad = np.isfinite(Y[:, 0]), np.isnan(Y[:, 0])
        rows.append(pd.DataFrame(dict(scenario=sc, q=q, P_m=Y[:, 0], A_kkm2=Y[:, 1], E_gw=Y[:, 2])))
        v = Y[ok, 0]
        pq = np.where(np.isinf(Y[~bad, 0]), 1e9, Y[~bad, 0])
        quant.append((sc, q, n, int(bad.sum()), ok.sum() / (n - bad.sum()), *np.percentile(v, [5, 25, 50, 75, 95]),
                      *[x if x < 1e8 else np.inf for x in np.percentile(pq, [5, 50, 95])]))
        r = pd.Series(np.where(ok, 1 / np.where(ok, Y[:, 0], 1), 0)).rank()
        for j, nm in enumerate(names):
            rank.append((sc, q, nm, np.corrcoef(U[:, j].argsort().argsort(), r)[0, 1]))
    return ("パラメータ不確実性の伝播", {}, {
        "samples": pd.concat(rows), "quantiles": pd.DataFrame(quant, columns=[
            "scenario", "q", "n", "errors", "feasible_fraction", "p5", "p25", "p50", "p75", "p95", "all_p5", "all_p50", "all_p95"]),
        "rank_corr": pd.DataFrame(rank, columns=["scenario", "q", "parameter", "spearman"])},
        {"lhs_n": n, "seed": SEED, "rank_output": "1/P_min"}, "仮定+実測係数")


def exp007():
    """長期動態(初期人口2000万人は計算例であり、推定値ではない)。"""
    e, H = load_economy(), 1000
    rep = population.replacement_tfr(population.survival())
    cases, traj = [], []
    for tfr_name, tfr in (("置換水準", rep), ("1.42(日本2014)", 1.42), ("1.15(日本2024)", 1.15)):
        for rho in (0.5, 0.8, 0.9, 0.95, 0.99):
            for ry in (0, 10, 100):
                r = longrun.run(e, 20.0, H, tfr, rho, ry)
                T = r.lifetime(0.8)
                cases.append((tfr_name, tfr, rho, ry, T, *[r.service[h] for h in (1, 10, 50, 100, 500, 1000)],
                              float(np.ptp(r.in_use + r.reserve + r.dissipated))))
                if (rho, ry) in ((0.5, 10), (0.9, 10), (0.99, 100)):
                    traj.append(pd.DataFrame(dict(case=f"TFR {tfr_name}, ρ={rho}, 備蓄{ry}年", tfr=tfr, rho=rho,
                                                  reserve=ry, year=np.arange(H + 1), service=r.service, population=r.pop)))
    no = longrun.run(e, 20.0, 100, rep, 0.9, 10, reinvest=False)
    # 採取で補う場合: extraction = 1-rho なら定常
    ss = longrun.run(e, 20.0, H, rep, 0.9, 0, extraction_share=0.1)
    grid = [(rho, ry, depletion_time(ry, 1.0, rho)) for rho in np.linspace(0, 0.995, 200) for ry in (1, 10, 50, 100)]
    s = dict(replacement_tfr=rep, life_expectancy=population.life_expectancy(population.survival()),
             halving_no_reinvest_years=no.lifetime(0.5), analytic_halving=np.log(0.5) / np.log(1 - e.delta),
             steady_with_extraction_min_service=ss.service.min(), P0=20.0, threshold=0.8,
             max_mass_error=max(c[-1] for c in cases))
    return ("外部供給停止後の長期動態", s, {
        "cases": pd.DataFrame(cases, columns=["tfr_name", "tfr", "rho", "reserve_years", "T_service80", "s1", "s10", "s50",
                                              "s100", "s500", "s1000", "mass_error"]),
        "trajectories": pd.concat(traj), "depletion": pd.DataFrame(grid, columns=["rho", "reserve_years", "T"])},
        {"horizon": H, "q": 0.7}, "計算例(仮定の初期条件)")


def exp008():
    """産業停止の連鎖。"""
    t = np.load(PROCESSED / "wiod2014_JPN.npz")
    keep = t["x"] > 0
    x, codes = t["x"][keep], t["codes"][keep]
    A = coefficients((t["Zd"] + t["Zm"])[np.ix_(keep, keep)], x)
    dom = (x - t["exp"][keep]) / (x - t["exp"][keep] + t["Zm"].sum(1)[keep] + t["Fm"].sum(1)[keep])
    rng = np.random.default_rng(SEED)
    import networkx as nx
    rows, imp, perc, net = [], [], [], []
    for tau in (0.005, 0.01, 0.02, 0.03, 0.05, 0.1):
        g = network.graph(A, tau)
        scc = max(len(c) for c in nx.strongly_connected_components(g))
        net.append((tau, g.number_of_edges(), scc))
        bt, pr = nx.betweenness_centrality(g), nx.pagerank(g.reverse(), weight="weight")
        for i, c in enumerate(codes):
            cap = np.ones(len(x))
            cap[i] = 0
            f = network.cascade(A, tau, cap)
            rows.append((tau, c, 1 - f @ x / x.sum(), int((f == 0).sum()) - 1, x[i] / x.sum(), bt[i], pr[i]))
        f = network.cascade(A, tau, dom)
        imp.append((tau, f @ x / x.sum()))
        if tau in (0.01, 0.03, 0.1):
            p = network.percolation(A, x, tau, np.linspace(0, 0.6, 13), 200, rng)
            perc += [(tau, *r) for r in p]
    return ("産業停止の連鎖と頑健性", {}, {
        "single_failure": pd.DataFrame(rows, columns=["tau", "code", "output_loss", "extra_failed", "own_share", "betweenness", "pagerank"]),
        "import_stop": pd.DataFrame(imp, columns=["tau", "remaining_output"]),
        "percolation": pd.DataFrame(perc, columns=["tau", "removed", "scc", "functional", "functional_sd"]),
        "network": pd.DataFrame(net, columns=["tau", "edges", "largest_scc"])},
        {"trials": 200, "seed": SEED}, "実測係数+仮定の閾値")


def exp009():
    """検証: 解析解との照合・整数緩和の誤差・物理モジュールの基準値。"""
    e = load_economy()
    rows = []
    for sc, q in (("S1", .7), ("S1", .9), ("S2", 1.), ("S3", .9), ("S7", 1.), ("S8b", 1.)):
        m = build(sc, living_standard=q)
        a, b = m.solve("P"), m.solve("P", relax=True)
        rows.append((sc, q, a.P, b.P, a.P / b.P - 1, a.detail["resid"]))
    p = config.parameters()
    prim = {k: (1 - p[f"recycle_{k}"]) * p[f"use_{k}"] for k in ("al", "cu", "p", "ag")}
    prim["fe"] = (1 - p["recycle_fe"]) * p["use_fe"] * e.x[SECTORS.index("METAL")] / e.pop
    rk = [(f, *rock_requirement({k: v * f for k, v in prim.items()}, p["rock_recovery"])) for f in (1.0, 0.5, 0.2, 0.1)]
    ar = np.geomspace(0.01, 400, 60)
    h = pd.DataFrame(dict(area_kkm2=ar, q_max_wm2=heat.capacity_gw(ar, 1, p["heat_rad"], p["mix_height"], p["wind_speed"]) / ar))
    s = dict(field_area_m2=food.field_area(p), vertical_farm=food.vertical_farm(p),
             rock_t_per_capita_base=rk[0][1] / 1e3, rock_limiting=rk[0][2], crust=CRUST,
             per_element_rock_t={k: v / (CRUST[k] * p["rock_recovery"]) / 1e3 for k, v in prim.items()},
             kanto_q_max=float(heat.capacity_gw(KANTO, 1, p["heat_rad"], p["mix_height"], p["wind_speed"]) / KANTO),
             kanto_heat_gw=float(heat.capacity_gw(KANTO, 1, p["heat_rad"], p["mix_height"], p["wind_speed"])))
    return ("検証と物理モジュールの基準値", s, {"relaxation": pd.DataFrame(
        rows, columns=["scenario", "q", "P_mip", "P_lp", "gap", "max_violation"]), "heat": h,
        "rock": pd.DataFrame(rk, columns=["primary_multiplier", "rock_kg_pc", "limiting"])}, {}, "解析・仮定")


def exp010():
    """Sobol' 大域感度。"""
    key = ["employment_ratio", "scale_multiplier", "fixed_share", "knowledge_staff", "reserve_margin", "energy_intensity",
           "electrification", "pv_capex", "storage_hours", "living_standard"]
    sob = []
    for sc, names in (("S1", key), ("S7", [k for k in key if k not in ("pv_capex", "storage_hours")] +
                                    ["automation", "robot_capex"])):
        S1, ST, c1, ct, z, nb = uncertainty.sobol(sc, names, 9, SEED, S7R if sc == "S7" else None)
        sob += [(sc, a, *v, z, nb) for a, *v in zip(names, S1, ST, c1, ct, strict=True)]
    return ("Sobol' 大域感度", {}, {"sobol": pd.DataFrame(
        sob, columns=["scenario", "parameter", "S1", "ST", "S1_ci", "ST_ci", "infeasible_fraction", "dropped_rows"])},
        {"sobol_base": 512, "seed": SEED, "output": "P_ref/(P_ref+P_min)", "P_ref_m": 10}, "仮定+実測係数")


ALL = {f"EXP-{i:03d}": f for i, f in enumerate((exp001, exp002, exp003, exp004, exp005, exp006, exp007, exp008, exp009, exp010), 1)}

if __name__ == "__main__":
    sys.stdout.reconfigure(encoding="utf-8")
    for eid in sys.argv[1:] or ALL:
        t0 = time.time()
        title, summary, tables, settings, cls = ALL[eid]()
        save(eid, title, summary, tables, settings, cls)
        print(f"{eid} {title}: {time.time() - t0:.1f}s")
