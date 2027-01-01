# 最適化と不確実性

**混合整数線形計画**: 変数約120、制約約140(S7)。HiGHS(分枝限定法)で1問あたり約10 ms。最悪計算量は整数変数に対し指数的だが、整数変数は国内生産の選択と炉数だけ。
**多目的**: 重み付き和を使わず、ε制約法(他目的に上限を課して順に解く)と辞書式最小化を用いる。非凸なパレート点も得られる。
**命題**: 不可分性がなければ最小人口は0。必要労働が供給を上回る生活水準では規模によらず実行不可能(論文 6.6節)。
**感度**: Saltelli型標本、一次指数は中心化した Saltelli 2010 推定量、総合指数は Jansen 推定量。評価回数 $N(d+2)$。最小人口は実行不可能で定義されないため有界変換した量を使う。
**制約**: 線形。規模による技術選択や価格を含まない。

```python
import numpy as np
from shinagawa_rail.optimization.mvc import build
m = build("S7"); base = m.solve("P")
for cap in np.linspace(base.A, 0.5 * base.A, 4):
    s = m.solve("P", {"A": cap}); print(round(s.A, 1), round(s.P, 2), round(s.E, 1))
```
