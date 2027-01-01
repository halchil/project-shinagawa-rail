<!-- 自動生成: scripts/run_checks.py -->
# 検査結果

実行: 2027-01-01 10:34、所要 52 秒

| 検査 | 結果 | 内容 |
|---|---|---|
| 既存モデルの試験(第000論文) | 合格 | 17 passed in 0.76s |
| 既存MILPの試験(第000論文) | 合格 | 15 passed in 2.36s |
| MCC-R1 の試験(第001論文) | 合格 | 40 passed in 4.45s |
| 研究管理・Excel・CSVの試験 | 合格 | 9 passed in 2.90s |
| 静的検査 ruff | 合格 | All checks passed! |
| 第000論文の回帰 | 合格 | 凍結ファイルの変化 0件。詳細は regression_000.md |
| 第001論文PDFの検査 | 合格 | 50ページ、図の見出し 23/23、フォント埋込 済、文字のないページ なし、未解決の参照 なし |
| ダッシュボードの描画とリンク | 合格 | 12画面を描画。失敗 なし、リンク切れ なし |

## 試験の対応

| 要件 | 試験 |
|---|---|
| 単位 | `test_haul_units`, `test_layer_economy_units_and_balance` |
| 質量・エネルギー収支 | `test_mass_balance_all_layers`(電力・燃料の層を含む。物理量のエネルギー収支は `test_mvc.py`) |
| 流量保存 | `test_flow_conservation_potential` |
| 孤立・全結合・N=1・容量0 | `test_isolated_cells_do_not_interact`, `test_complete_graph_algebraic_connectivity`, `test_single_cell_*`, `test_full_link_loss_equals_isolation`, `test_zero_capacity_stops_function` |
| 自律性の範囲と需要0 | `test_autonomy_range_and_zero_demand`, `test_autonomy_closed_form` |
| 小規模の既知問題 | `test_renewal_bifurcation`, `test_failure_distribution_matches_simulation`, `test_critical_delay_and_seed` |
| 整数緩和 | `test_integer_relaxation_is_lower_bound` |
| 複数乱数の再現性 | `test_seed_reproducibility` |
| ID重複・参照 | `test_ids_unique_and_references_exist`, `test_check_detects_errors` |

## 検査していないこと

- 現実のデータによる妥当性の確認。
- Microsoft Excel での表示(openpyxl で読み込み、内容と書式の設定だけを確認)。
- 画面の見た目の自動判定(描画の有無とリンクだけを確認)。
