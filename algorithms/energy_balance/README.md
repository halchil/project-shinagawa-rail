# エネルギー収支と排熱

**電力収支**: 発電端電力 × (1−送電損失) ≥ 産業 + 家計 + 植物工場 + 自動化 + 資源回収。
**供給能力**: 年間量とは別に、1基停止時の最大需要を満たす条件を課す。
**人工光栽培**: 必要電力 = 食料エネルギー / (光合成変換 × LED効率) × 空調倍率。
**排熱**: $Q_{max}=\Delta T(\lambda_rA+\rho c_pHu\sqrt A)$。凹関数なので折れ線の弦で下から近似する(安全側)。
**制約**: 電力と熱を分けて収支をとるが、温度水準(エクセルギー)は扱わない。太陽光は正味排熱ゼロとする第一近似。季節変動なし。

```python
from shinagawa_rail import config
from shinagawa_rail.models import food, heat
print(food.vertical_farm(config.parameters())["power_kw"])                 # 約7.3 kW/人
print(heat.capacity_gw(32.424, dT=1, lam_r=3, H=800, u=3) / 32.424)        # 約19 W/m2
```
