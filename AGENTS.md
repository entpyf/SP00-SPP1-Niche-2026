# AGENTS — SP00-SPP1-Niche-2026

面向 Cursor 与自动化 Agent 的简要约定（与 `README.md` 互补，偏执行级）。

## 项目是什么

- **WSL (Ubuntu) + `pixi`** 隔离环境；在仓库根目录执行 `pixi install` 后，用 `pixi run Rscript ...` 跑 `scripts/`。
- **单细胞**参考：`data/paths.R` 的 `sc_qs_path`（Tumor 组、RCTD 用简化 celltype，见 `Function/simplify_celltype.R`）。
- **空间**：`SPACE_DIR` 下六张片（含 MRQ, QJF, PYY, ZF, ZMX, ZYY 等），RCTD 在 `tmp/objects/rctd/`，niche 在 `tmp/objects/niche/`。

## 配色（必读）

- **全局色板**来自 `sc_colors_rds`：`/home/panyufei_01/projects/02_2025qsdata/20251002sample28_colors.rds`（与 `README` 同步）。
- **读入与映射**：仍放在既有 `Function/plot_theme.R` 中（`read_sample28_colors`、连续色 `ramp_2ct`、离散/堆积/共识 `palette_celltype_stack`、`colors_for_group_labels` 等），不要为了换色新增单独脚本。
- **跨切片一致**：同一 cell type / 共识簇 / 图例项应在各张空间图上使用相同颜色映射；不要在各脚本里硬编码不同 hex。
- **H&E 底图上的空间高亮**（`plot_spatial_weight`、`plot_spatial_factor` 等）：低值/背景倾向 **灰色**；高亮/离散类别用 `spatial_safe_palette` / `spatial_safe_color`，**避免** 粉、红、紫、白等与 H&E 易混的颜色。
- **空间连续图**通过 `Function/plot_theme.R` 的 `plot_spatial_weight(..., custom_ramp=)`；勿在无理由时改回未接色板的 `viridis` 作为主出图方案。
- **分类空间图图例**：`plot_spatial_factor` 仅对**当前切片实际出现的** `group.by` 水平设 `scale_fill_manual` 的 `limits`/`breaks`，避免空图例项。

## 结果目录

- 最终图：`output/figures/`；最终表：`output/tables/`。
- 大对象与缓存：`tmp/objects/`、`tmp/plot_data/`；勿把可重算缓存当唯一交付物。

## Niche 与共识

- **Niche 邻域**：方案 C，`n_ring=1`（六邻居），半径由 `Function/niche_visium.R` 的 `estimate_visium_radius` 按切片几何算。
- **批处理**：`scripts/20260426_05_*`（RCTD）、`06`（`RunSPP1NicheForSample`）、`07`（跨切片 consensus）。改配色时优先改 `plot_theme.R` / 管道内调用，少复制粘贴 hex。
- **可视化脚本**：`scripts/20260422_03_visualize_SPP1_Macro.R` 在六张切片上各出一份 **`Macro_subtypes_panel`**（读已有 RCTD 对象，不重算反卷积）。
- **解读共识簇（C1/C2/C3 等）**：`output/tables/consensus/SPP1_consensus_composition.tsv` 的**原始比例**常被上皮等大类主导，差异常不明显；对比差异应优先看 **`SPP1_local_niche_profile_bg_corrected.tsv`**（及汇总到共识后的背景校正结果），区分的是**相对背景富集**而非绝对占比。需要向读者展示时，可补「去大类后的 composition」或 **enrichment heatmap**，与 AGENTS 本条一致即可。

## Git

- 提交时 **Contributors 仅本人**；不要出现 `cursoragent` / `Cursor` 等作为作者。

## 相关文档

- 对外（GitHub）`README.md` 刻意简短；**完整路径、参数、流程、输出清单** 以 `docs/project_plan.md` 为准。
- 人类可读总览与索引：`docs/project_plan.md`、`RESULT_INDEX.md`（若存在）。

最后更新：2026-04-26（空间安全色、跨切片一致、共识解读说明、`plot_spatial_factor` 图例、`Macro_subtypes` 全片）。
