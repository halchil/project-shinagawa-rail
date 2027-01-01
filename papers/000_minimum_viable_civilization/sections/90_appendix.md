# 付録 {-}

## A 数式導出の補足 {-}

**式(5.1)の導出。** 定常状態では設備ストック $k_jx_j$ のうち毎年 $\delta k_jx_j$ を更新する。更新投資の部門構成を $b$($\sum_i b_i=1$)とすると、部門 $i$ への投資需要は $b_i\sum_j\delta k_jx_j$ である。財の収支 $x=Ax+b(\delta k)^\top x+y$ を整理して $(I-\tilde A)x=y$ を得る。非負行列 $\tilde A$ について $\rho(\tilde A)<1$ は $(I-\tilde A)^{-1}=\sum_n\tilde A^n\ge0$ と同値である。設備構成が部門によらず共通の $b$ であるという仮定は粗い。

**式(4.5)の導出。** 高さ $H$、幅 $L$ の断面を風速 $u$ の空気が通過し、出口で $\Delta T$ だけ昇温しているとすると、運び去る熱は $\rho_ac_p\,(HL)\,u\,\Delta T$ である。放射復元は面積に比例し $\lambda_rL^2\Delta T$ である。和をとり $L=\sqrt A$ とした。$\lambda_r$ の目安は黒体の $4\sigma T^3=5.4$ W/m²/K(288 K)で、温室効果により実効値は小さくなる。

**合成経済での解析解。** 投入と設備がなく、部門数 $N$、各部門の一人当たり消費 $c$、労働係数 $l$ が共通で、1部門だけに最小規模 $M$ がある場合、$\lambda P=lcNP+\sigma l(M-cP)$ より $P^*=\sigma lM/(\lambda-lcN+\sigma lc)$ となる。テストではこの値と数値解が相対誤差$10^{-5}$で一致する。

## B データ定義 {-}

`data/data_catalog.csv` と `docs/variables.md` を参照。

## C アルゴリズム {-}

`algorithms/` に各手法の背景、計算量、適用条件、使用例を記した。

## D 主張から結果への追跡表 {-}

| 主張 | 式 | データ・設定 | 実装 | 実験 | 図表 |
|--------------|------|------------|--------------------------|----------|--------|
| 輸入依存率は人口とともに低下 | ― | D001, D010 | `experiments/run.py` exp002 | EXP-002 | 図16 |
| S1は$q=1$で実行不可能 | 6.2–6.12 | parameters, S1 | `optimization/mvc.py` | EXP-003, 006 | 表9.1, 9.2 |
| 臨界生活水準 | 命題2 | 同上 | exp003 `critical_q` | EXP-003, 005 | 図19 |
| 面積は水が支配 | 6.9, 6.10 | irrigation | `optimization/mvc.py` | EXP-005 | 図7 |
| 排熱が面積の下限を作る | 4.5, 6.11 | heat_* | `models/heat.py` | EXP-005 | 図9 |
| 備蓄は有限期間 | 4.3 | ― | `models/materials.py` | EXP-007 | 図10 |
| 銅が岩石量を律速 | 4.4 | L081, use_cu | `models/materials.py` | EXP-009 | 4.3節 |
| 連鎖停止は閾値に依存 | ― | D001, τ | `analysis/network.py` | EXP-008 | 図15 |
| 最小規模が最大の不確実性 | ― | 探索範囲 | `analysis/uncertainty.py` | EXP-010 | 図14 |

## E パラメータ一覧 {-}

{{table_params}}

: 表E.1 パラメータ。区分 A=実データから算出、B=文献・公的資料、C=仮定、D=導出

![水循環の模式図](figures/fig04_water_cycle.svg)
