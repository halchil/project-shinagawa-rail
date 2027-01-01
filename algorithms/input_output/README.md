# 産業連関分析と設備再生産

**背景**: 部門 $j$ の産出1単位に部門 $i$ の投入 $a_{ij}$ が必要なら $x=Ax+y$、$x=(I-A)^{-1}y$。
**条件**: $A\ge0$ のとき、非負の $y$ に対し非負の有限解があることは $\rho(A)<1$ と同値。設備更新を内生化した $\tilde A=A+b(\delta k)^\top$ でも同様。
**入出力**: $A$ (n×n)、$y$ (n) → $x$ (n)。条件を満たさなければ `ValueError`。
**計算量**: $O(n^3)$。
**制約**: 係数一定、代替なし、金額ベース。物理量の収支は別モジュールで扱う。

```python
import numpy as np
from shinagawa_rail.models.input_output import total_output, spectral_radius
A = np.array([[0.1, 0.3], [0.2, 0.2]])
print(spectral_radius(A), total_output(A, [10, 20]))   # 産出 [21.2, 30.3]
```
