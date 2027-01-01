# 産業ネットワークと連鎖停止

**モデル**: $a_{ij}\ge\tau$ の投入を不可欠とし、$f_j=\min(\mathrm{cap}_j,\min_{i\in\text{不可欠}}f_i)$ の最大不動点を求める。写像は単調で $f$ は減少し続けるため、最大 $n$ 回で一意に停止する。
**計算量**: 1回 $O(n^2)$、全体 $O(n^3)$。
**区別**: 最大強連結成分(接続性)と、連鎖後の操業産出(生産継続能力)は一致しない。
**制約**: 在庫、代替、時間遅れなし。$\tau$ は未知なので必ず掃引する。集約部門の不可欠性は品目レベルと異なる。最小カットと代替経路の解析は未実装。

```python
import numpy as np
from shinagawa_rail.analysis.network import cascade
A = np.zeros((4, 4)); A[0, 1] = A[1, 2] = 0.2
print(cascade(A, 0.1, np.array([0, 1, 1, 1.0])))      # [0 0 0 1]
```
