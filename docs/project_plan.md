# SP00-SPP1-Niche-2026 · 分析方案与图表清单

Author: Yufei  ·  Date: 2026-04-22  ·  WSL + pixi

---

## 1. 研究目标（一句话）

以 Tumor 单细胞为参考，反卷积 HNSCC Visium 切片（MRQ），定位 **SPP1 巨噬细胞 (`SPP1_Macro`)** 的空间分布，并分析其细胞邻域（cell niche）的组成异质性。

## 2. 数据输入

| 数据 | 路径（Linux / WSL） | 备注 |
|------|---------------------|------|
| 单细胞参考 | `/home/panyufei_01/projects/02_2025qsdata/20250106sample28_allcelltype_detailed.qs` | Seurat v4.1.3, 36684 × 103779, 全 Tumor |
| 空间 Visium | `/mnt/e/workspace/SP00-CellNiche-2025/analysis_visium/Visium_data/Visium_HPV/MRQ.Seurat_5.1.qs` | Seurat 5.1, VisiumV2, 36620 × 792 |

## 3. 分析流程

```mermaid
flowchart LR
  sc[(sc ref qs<br/>103779 cells)] -->|filter group==Tumor| tumor
  tumor -->|simplify_celltype<br/>→ 21 类| grained
  grained -->|downsample 500/class<br/>→ 9158 cells| ds
  ds -->|spacexr::Reference| ref[(RCTD Reference)]
  visium[(MRQ Visium qs<br/>792 spots)] -->|nFeature>=500| visf[(743 spots)]
  ref --> rctd{{run.RCTD<br/>doublet_mode=multi}}
  visf --> rctd
  rctd -->|weights 挂 meta.data| seu[(MRQ.Seurat.RCTD.qs)]
  seu -->|SpatialFeaturePlot| plots1[每 celltype 权重图]
  seu -->|SPP1_Macro top10%| query[75 spot]
  query -->|CalNichMatrix r=333px| nmat[niche 矩阵]
  nmat -->|RcppML::nmf k=3| nmf[W 75x3]
  nmf -->|FindClusters res=0.5| subs[3 SPP1 niche]
  subs --> plots2[空间高亮 + 堆积柱图]
```

## 4. 关键参数 & 踩坑

| 项 | 值 | 决策依据 |
|---|---|---|
| 单细胞 Tumor 过滤 | `group == "Tumor"` | 数据探查：`group` 列全部 Tumor，等价全选；保留显式防御 |
| celltype 字段 | `detailed_celltype_simpleT` | 唯一完整包含 5 个 Macro 亚型的列 |
| 粒度合并后类数 | **21** | Ep1-Ep9→Epithelial，CD4/CD8 亚群合并，Macro 5 亚型保留 |
| Reference downsample | 500 cells/class | 果子学踩坑：RCTD 构建速度 + 不损精度 |
| RCTD doublet_mode | `"multi"` | Visium 标准；HD/stereo-seq 才用 `"doublet"` |
| RCTD 并发 | BLAS 8 线程 + `max_cores=1` | 内部矩阵分解已并行，外层再并行会卡顿 |
| 邻域半径 r | `n_ring = 1` → ~408 px ≈ 100 μm（自动估） | Visium 六边形 1 ring = 6 直接邻居；用 `dbscan::kNN(k=6)$dist[, 6]` 的 q50 × 1.05 自动校准每张切片，避免硬编码 px/μm 换算 |
| SPP1 spot cutoff | **top 10% quantile** (非绝对阈值) | 数据探查：SPP1_Macro max=0.051，q95=0.003，果子学 CAF>=0.5 阈值不适用 |
| NMF k | 3 | 75 spot 体量偏小，k=5 易不收敛 |
| FindClusters resolution | 0.5 | res=0.2 只出 1 类，0.5 出 3 类 |

## 5. 输出清单

### 5.1 数据产物
| 文件 | 说明 |
|------|------|
| `tmp/objects/reference/tumor_RCTD_reference.qs` | RCTD Reference（spacexr 对象，中间对象） |
| `tmp/objects/reference/tumor_subset_downsampled.qs` | downsample 后的 Seurat 对象（9158 cells，中间对象） |
| `output/tables/rctd/celltype_table.tsv` | 合并后 21 类 celltype 计数 |
| `tmp/objects/rctd/MRQ.Seurat.RCTD.qs` | Visium Seurat + 21 celltype 权重（meta.data，中间对象） |
| `tmp/objects/rctd/MRQ.RCTD.rds` | 原始 RCTD 结果对象（便于重算） |
| `tmp/objects/niche/MRQ_SPP1_niche.qs` | 75 个 SPP1 中心 spot + NMF + SPP1_niche 标签（中间对象） |
| `output/tables/niche/MRQ_SPP1_niche_composition.tsv` | 3 个 SPP1 niche × 21 celltype 的平均组成矩阵 |

### 5.2 图表
| 路径 | 内容 | 用途 |
|------|------|------|
| `output/figures/MRQ/SPP1_Macro_weight.{png,pdf}` | SPP1_Macro RCTD 权重空间图 | 定位 SPP1 巨噬细胞富集区 |
| `output/figures/MRQ/SPP1_gene_expression.{png,pdf}` | SPP1 基因 log-normalized 表达 | 基因水平验证 |
| `output/figures/MRQ/SPP1_Macro_vs_SPP1_gene.{png,pdf}` | 并列对比 | Figure 主图候选 |
| `output/figures/MRQ/Macro_subtypes_panel.png` | 5 个 Macro 亚型并列 | Macrophage 异质性 |
| `output/figures/MRQ/all_celltype_weights/*.png` | 21 个 celltype 逐一 | 附件/补充图 |
| `output/figures/MRQ/SPP1_niche_highlight.{png,pdf}` | SPP1 center + 邻居高亮 | niche 空间结构 |
| `output/figures/MRQ/SPP1_sub_niche_map.png` | 3 个 SPP1 子 niche 空间分布 | 异质性空间展示 |
| `output/figures/MRQ/SPP1_niche_composition.{png,pdf}` | 3 子 niche × 21 celltype 堆积柱图 | 核心结果图 |

## 6. MRQ 初步结果解读

> 2026-04-25 更新：邻域半径改为 Visium 1 ring（6 直接邻居 ≈ 100 μm）后的结果

3 个 SPP1 niche 亚型的细胞组成（n_ring = 1, r ≈ 408 px ≈ 100 μm，平均 6.5 邻居/SPP1 中心）：

| Niche | n_spot | 上皮 | 关键邻近细胞 | 解读 |
|-------|--------|------|---------------|------|
| **SPP1_N0** | 33 | ~75% | Fibroblast ~8%, Endothelial ~3%, KRT_Macro ~5%, Lymphovascular, CD4_T, Myofibroblast | **Tumor-stroma interface niche**——SPP1 巨噬细胞与基质细胞、KRT_Macro、淋巴管共定位 |
| **SPP1_N1** | 23 | ~98% | 极少量其它免疫成分 | **Tumor core with infiltrating SPP1+ TAM**——肿瘤上皮内的 SPP1 巨噬细胞 |
| **SPP1_N2** | 19 | ~100% | 纯上皮 | **纯肿瘤核心区** |

> 结论草案：SPP1 巨噬细胞在 MRQ 切片中呈现明显的空间异质性。N0 niche 富集于肿瘤-基质交界处，与基质细胞、淋巴管、KRT_Macro 共定位；N1/N2 则代表肿瘤核心区域内的 SPP1+ TAM。该结果与 SPP1+ TAM 在肿瘤边缘促纤维化、调节免疫微环境的文献一致。

### 6.1 半径定义的演化记录

| 版本 | 半径 r | 平均邻居 | niche 数 | 备注 |
|------|--------|----------|----------|------|
| v1 | `100/0.3 = 333 px` (果子学固定) | **0.14** ❌ | — | 本切片 1 ring 实际 ~388 px，333 px 抓不到邻居 |
| v2 | `median(kNN k=2) × 2.2 = 794 px` | 12.0 | 4 | 经验系数，物理含义模糊 |
| v3 (当前) | `kNN(k=6)[, 6] q50 × 1.05 = 408 px` | **6.5** ✓ | **3** | 严格对应 1 ring 6 邻居语义，与参考"100 μm"一致 |

## 7. 批量 SPP1 niche 与跨切片 consensus（2026-04-26）

### 7.1 批量 RCTD

新增脚本：`scripts/20260426_05_RCTD_batch_remaining_slides.R`

范围：`QJF, PYY, ZF, ZMX, ZYY`。`MRQ` 沿用前序已经用同一 Tumor reference 生成的 `tmp/objects/rctd/MRQ.Seurat.RCTD.qs`。

输出摘要：`output/tables/rctd/batch_RCTD_summary.tsv`

| sample | raw_spots | filtered_spots | celltypes | elapsed_min |
|--------|-----------|----------------|-----------|-------------|
| QJF | 601 | 509 | 21 | 7.8 |
| PYY | 1006 | 996 | 21 | 11.2 |
| ZF | 862 | 853 | 21 | 9.4 |
| ZMX | 798 | 754 | 21 | 8.9 |
| ZYY | 1636 | 1615 | 21 | 16.0 |

### 7.2 六张切片 SPP1 niche

新增脚本：`scripts/20260426_06_SPP1_niche_batch_all_slides.R`

统一参数：

- `SPP1_Macro` center：top-10% 且 `> 0`
- 半径：`n_ring = 1`，即 Visium 六边形 1-ring（6 直接邻居，约 100 μm）
- `nmf_k = 3`
- `FindClusters(resolution = 0.5, k.param = 10)`

输出摘要：`output/tables/niche/SPP1_batch_niche_summary.tsv`

| sample | filtered_spots | SPP1_center | radius_px | mean_neighbors | local_niches |
|--------|----------------|-------------|-----------|----------------|--------------|
| QJF | 509 | 51 | 299.9 | 6.2 | 3 |
| PYY | 996 | 100 | 300.9 | 6.5 | 3 |
| MRQ | 743 | 75 | 407.8 | 6.5 | 3 |
| ZF | 853 | 86 | 405.5 | 6.8 | 5 |
| ZMX | 754 | 76 | 301.6 | 6.8 | 5 |
| ZYY | 1615 | 162 | 301.6 | 6.6 | 6 |

说明：六张切片的平均邻居数均接近 6，说明 `estimate_visium_radius(n_ring = 1)` 与 Visium 一圈邻居的技术定义一致。

### 7.3 跨切片 consensus clustering

新增脚本：`scripts/20260426_07_SPP1_niche_consensus_across_slides.R`

核心逻辑参考果子学 `Visium_03_cell_niche_across_slide.Rmd`：

1. 每张切片先得到局部 `SPP1_N*`。
2. 对每个局部 niche 计算平均邻域组成。
3. 用该切片全局 RCTD 组成做背景校正：`local_profile / slide_background`。
4. 基于背景校正后的 profile 做 Pearson correlation。
5. 层次聚类后 `cutree(k = 3)` 得到全局 `SPP1_C1/C2/C3`。

输出目录：`output/tables/consensus/`、`output/figures/consensus/`、`tmp/objects/consensus/`

关键文件：

- `SPP1_consensus_mapping.tsv`
- `SPP1_consensus_summary.tsv`
- `SPP1_local_niche_profile_raw.tsv`
- `SPP1_local_niche_profile_bg_corrected.tsv`
- `SPP1_consensus_correlation_heatmap.png/pdf`
- `SPP1_consensus_composition.png/pdf`

Consensus 结果：

| consensus | local_niches | spots | samples |
|-----------|--------------|-------|---------|
| SPP1_C1 | 13 | 253 | MRQ, PYY, QJF, ZF, ZMX, ZYY |
| SPP1_C2 | 7 | 166 | PYY, QJF, ZF, ZYY |
| SPP1_C3 | 5 | 131 | MRQ, PYY, ZMX, ZYY |

### 7.4 输出对象

每张切片：

- `tmp/objects/rctd/{sample}.Seurat.RCTD.qs`
- `tmp/objects/niche/{sample}_SPP1_role_seurat.qs`
- `tmp/objects/niche/{sample}_SPP1_niche.qs`
- `tmp/objects/consensus/{sample}_SPP1_consensus_role_seurat.qs`
- `tmp/objects/consensus/{sample}_SPP1_consensus.qs`
- `output/figures/{sample}/SPP1_consensus_spatial_map.png/pdf`

## 8. 后续扩展（本次暂不实现）

- [ ] 集成 CellChat / LIANA 验证 SPP1 consensus niche 内 SPP1→CD44/ITGA5 信号通路
- [ ] 用 NanoString / HD 数据做单细胞分辨率验证
