"""到着差の共通枠組み。T_ext=D/c、Δ=T_ext-T_first。長さは光年、時間は年(c=1)。"""
import numpy as np
from common import D_LY, load, save, table


def delta_static(n, f=1.0, tau=0.0, tprep=0.0, D=D_LY):
    """経路の割合 f だけが速さ n(>1)の既存領域。直列の場合の到着差。"""
    return D - (tprep + tau + (1 - f) * D + f * D / n)


def f_threshold(n, tau, tprep=0.0, D=D_LY):
    """Δ=0 となる割合。1 を超えたら解なし。"""
    return (tau + tprep) / (D * (1 - 1 / n))


def march(n, f, u, td=0.0, D=D_LY, N=200001):
    """近端から速さ u で高速領域を敷設しながら、td に出た信号を格子上で追う(前線を追い越せない)。

    各区間の終点に着く時刻 = max(信号の通過、区間の完成)。区間の完成 x/u。"""
    x = np.linspace(0, f * D, N)
    dx = x[1] - x[0]
    # t[i+1]=max(t[i]+dx/n, x[i+1]/u) を累積最大で解く
    k = np.arange(N) * dx / n
    t = k + np.maximum.accumulate(np.maximum(x / u - k, td))
    return float(t[-1] + (1 - f) * D)


def march_closed(n, f, u, td=0.0, D=D_LY):
    """閉じた式: 追いつかなければ td+fD/n、追いつけば fD/u。"""
    return max(td + f * D / n, f * D / u) + (1 - f) * D


def main():
    A, B = load("A"), load("B")
    nA, nB = A["cs_005"], D_LY / B["t_pi"]
    rows = []
    for u in (.1, .5, .9, 1.0):
        for td in (0, 1, 5, D_LY / u):
            a, b = march(nA, 1, u, td), march_closed(nA, 1, u, td)
            rows.append([u, td, a, b, D_LY - a, D_LY - (a - td)])
    table("cmp_sequential", ["u/c", "送信時刻 td_yr", "到着(数値)", "到着(式)", "Δ(準備開始から)", "Δ(送信から)"], rows)
    ft = []
    for name, n in (("A y=0.05", nA), ("B theta=pi", nB), ("A' y=-0.05", A["cpar_m005"])):
        for tau in (.01, .1, .5, 1.0, 2.0):
            f = f_threshold(n, tau)
            ft.append([name, tau, f, "可能" if f < 1 else "解なし"])
    table("cmp_threshold", ["例", "tau_yr", "f*", "判定"], ft)
    rng = np.random.default_rng(0)
    worst = -np.inf
    for _ in range(300):
        n, f, u, td = 1 + 5 * rng.random(), rng.random(), rng.uniform(.01, 1), 10 * rng.random()
        worst = max(worst, D_LY - march(n, f, u, td, N=2001))
    # 反例: 遠端側から予定時刻に点火された領域(設置先端の位相速度が c を超える)
    ph = march(nA, 1, 3.0, 0.0)
    save("cmp", dict(nA=nA, nB=nB, max_delta_from_start=worst, march_err=max(abs(r[2] - r[3]) for r in rows),
                     f_A_01=f_threshold(nA, .1), f_B_01=f_threshold(nB, .1), tau_max_A=delta_static(nA), tau_max_B=delta_static(nB),
                     seq_from_send_max=max(r[5] for r in rows), counter_phase=D_LY - ph))
    print(open(__file__.replace("compare.py", "../results/cmp.json"), encoding="utf-8").read())


if __name__ == "__main__":
    main()
