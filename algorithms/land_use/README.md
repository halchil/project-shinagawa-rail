# 土地利用

**収支**: $(1-\nu)A\ge$ 農地 + 植物工場 + 都市・道路 + 工業 + 太陽光 + 核融合 + 採掘。$\nu$ は自然環境の留保割合。
**水との関係**: 集水面積の条件 $\theta\omega A\ge$ 取水量 を別に課す。基準値ではこちらが面積を決める。
**制約**: 地形、用途の両立(屋根上太陽光など)、延床・地下・海上は区別しない。立体化は都市用地を係数で割り、不動産資本を増やすだけの粗い表現。

```python
from shinagawa_rail.optimization.mvc import build
m = build("S7"); s = m.solve("P")
for kind, item, v in m.breakdown(s):
    print(kind, item, round(v, 3))      # land: 千km2, power: GW
```
