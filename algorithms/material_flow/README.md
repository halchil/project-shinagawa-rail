# 物質フロー分析

**背景**: 使用中ストック $U$、備蓄 $S$、散逸 $W$ の質量保存(論文 式4.2)。
**主要な結果**: 定常需要 $m$、循環率 $\rho$ で備蓄は $T=S_0/((1-\rho)m)$ 年で尽きる。$\rho<1$ なら必ず有限。
**入出力**: 初期量、寿命、$\rho$、年数 → 3貯留の時系列と需要充足率。
**計算量**: $O(\text{年数})$。
**制約**: 寿命は指数型(毎年一定割合を廃棄)。元素の相互汚染と品位劣化を含まない。
**普通岩からの回収**: 同じ岩石から全元素を得るため、必要量は和でなく最大値で決まる。

```python
from shinagawa_rail.models.materials import depletion_time, rock_requirement
print(depletion_time(stock=10, demand=1, rho=0.9))          # 100年
print(rock_requirement({"cu": 4.0, "fe": 434.0}, 0.5))      # kg → 岩石kgと律速元素
```
