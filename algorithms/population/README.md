# 人口・労働

**労働の需給**: $\sum l_s[(1-\sigma)x_s+\sigma\bar x_s/(1+r)](1-\alpha w_s)+\dots\le\lambda P$。固定労働比率 $\sigma$ が小規模経済の負担を生む。
**コーホート要因法**: 1歳階級で $n_{a+1}(t+1)=s_an_a(t)$、出生 $=0.488\sum f_an_a$。移民なし。
**入出力**: 年齢別人口、合計特殊出生率、年数 → 年齢別人口の時系列。
**計算量**: $O(\text{年数}\times111)$。
**制約**: 死亡率は様式化したゴンペルツ型(平均寿命約84年)。出生年齢分布は正規形の仮定。教育期間と職種は扱わない。

```python
from shinagawa_rail.models import population as p
s = p.survival(); print(p.life_expectancy(s), p.replacement_tfr(s))        # 83.9, 2.07
N = p.project(p.stable_ages(s) * 20, tfr=1.15, years=100)                  # 2000万人から
print(N.sum(1)[[0, 50, 100]])
```
