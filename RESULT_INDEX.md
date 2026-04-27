# SP00-SPP1-Niche-2026 结果索引

Author: Yufei  
Date: 2026-04-26

## 目录原则

本项目结果已按“最终产物”和“可重算缓存”分开：

```text
output/
├── figures/   # 最终图，优先查看
└── tables/    # 最终表，优先查看

tmp/
├── objects/   # 可重算的大对象：qs/rds
├── plot_data/ # 精修图片用的绘图数据
└── logs/      # 运行日志
```

## 最重要的表格

| 文件 | 重要性 | 说明 |
|---|---|---|
| `output/tables/rctd/batch_RCTD_summary.tsv` | 高 | 5 张新切片 RCTD 运行 QC：spot 数、耗时、对象路径 |
| `output/tables/niche/SPP1_batch_niche_summary.tsv` | 高 | 六张切片 SPP1 niche QC：SPP1 center 数、1-ring 半径、邻居数、local niche 数 |
| `output/tables/consensus/SPP1_consensus_mapping.tsv` | 高 | local niche 到 consensus niche 的映射 |
| `output/tables/consensus/SPP1_consensus_summary.tsv` | 高 | 3 个 consensus niche 的样本覆盖和 spot 数 |
| `output/tables/consensus/SPP1_consensus_composition.tsv` | 高 | consensus niche 的细胞组成矩阵 |
| `output/tables/niche/{sample}_SPP1_niche_composition.tsv` | 中 | 每张切片 local niche 的细胞组成 |
| `output/tables/consensus/SPP1_local_niche_profile_bg_corrected.tsv` | 中 | consensus 聚类使用的背景校正矩阵 |
| `output/tables/consensus/SPP1_local_niche_profile_raw.tsv` | 中 | 未背景校正的 local niche 平均组成 |
| `output/tables/rctd/celltype_table.tsv` | 低 | Tumor reference 合并后的 21 类 celltype 计数 |

## 最重要的图片

| 文件/目录 | 重要性 | 说明 |
|---|---|---|
| `output/figures/consensus/SPP1_consensus_correlation_heatmap.png` | 高 | local niche 相似性热图；用于判断 consensus 分组是否合理 |
| `output/figures/consensus/SPP1_consensus_composition.png` | 高 | 3 个 consensus niche 的细胞组成主图 |
| `output/figures/{sample}/SPP1_consensus_spatial_map.png` | 高 | 每张切片上 consensus niche 的空间分布 |
| `output/figures/{sample}/SPP1_niche_composition.png` | 中 | 每张切片 local niche composition |
| `output/figures/{sample}/SPP1_niche_highlight.png` | 中 | SPP1 center + 1-ring neighbor 高亮 |
| `output/figures/{sample}/SPP1_sub_niche_map.png` | 中 | 每张切片 local niche 空间分布 |
| `output/figures/MRQ/SPP1_Macro_vs_SPP1_gene.png` | 中 | MRQ 中 RCTD SPP1_Macro 与 SPP1 基因表达对比 |
| `output/figures/MRQ/compare_*` | 低 | 旧 reference vs 新 Tumor reference 的一致性验证图 |

## 可重算缓存（不作为最终结果展示）

| 目录 | 内容 | 说明 |
|---|---|---|
| `tmp/objects/reference/` | `tumor_RCTD_reference.qs`, `tumor_subset_downsampled.qs` | reference 构建产物，可重算但耗时 |
| `tmp/objects/rctd/` | `{sample}.Seurat.RCTD.qs`, `{sample}.RCTD.rds` | RCTD 大对象，是 niche 的输入 |
| `tmp/objects/niche/` | `{sample}_SPP1_role_seurat.qs`, `{sample}_SPP1_niche.qs` | local niche 大对象 |
| `tmp/objects/consensus/` | `{sample}_SPP1_consensus*.qs` | consensus 写回后的大对象 |
| `tmp/plot_data/` | `*_plotdata.tsv`, `*_composition.tsv` | 精修图片用，避免重跑 RCTD/NMF |
| `tmp/logs/` | 运行日志 | 排错用 |

## 推荐阅读顺序

1. `output/tables/niche/SPP1_batch_niche_summary.tsv`
2. `output/tables/consensus/SPP1_consensus_summary.tsv`
3. `output/figures/consensus/SPP1_consensus_correlation_heatmap.png`
4. `output/figures/consensus/SPP1_consensus_composition.png`
5. `output/figures/{sample}/SPP1_consensus_spatial_map.png`

## 当前核心结论

- 六张切片均完成 `SPP1_Macro` top10% + Visium 1-ring niche。
- 每个 SPP1 center 平均邻居数约 6.2–6.8，符合 Visium 直接邻居定义。
- 跨切片 consensus 得到 3 类：`SPP1_C1`, `SPP1_C2`, `SPP1_C3`。
- 最终展示建议以 consensus 层级为主，local niche 作为补充。
