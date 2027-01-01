# アルゴリズム解説

実装は `src/shinagawa_rail/` にあり、ここには数理的背景、適用条件、使用例を置く。導出の詳細は論文 第4〜6章と付録A。

| 解説 | 実装 | 検証 |
|---|---|---|
| [input_output](input_output/README.md) | `models/input_output.py`, `preprocessing/aggregate.py` | `test_leontief_*`, `test_equipment_can_break_reproduction` |
| [material_flow](material_flow/README.md) | `models/materials.py` | `test_material_*`, `test_depletion_*`, `test_rock_*` |
| [energy_balance](energy_balance/README.md) | `models/heat.py`, `models/food.py`, `optimization/mvc.py` | `test_heat_*`, `test_vertical_farm_*` |
| [population](population/README.md) | `models/population.py`, `simulation/longrun.py` | `test_population_*`, `test_longrun_*` |
| [land_use](land_use/README.md) | `optimization/mvc.py` 制約(10)(11), `breakdown()` | `test_solution_conserves` |
| [optimization](optimization/README.md) | `optimization/mvc.py`, `analysis/uncertainty.py` | `test_closed_form_*`, `test_scale_invariance_*` |
| [network](network/README.md) | `analysis/network.py` | `test_cascade_known_graph` |

使用例は `uv run python` で動く。
