# SP00-SPP1-Niche-2026

**SPP1 巨噬细胞空间 niche 分析项目**

Author: Yufei · 2026-04-22

代码仓库：<https://github.com/entpyf/SP00-SPP1-Niche-2026>

---

## 一句话目的

用单细胞 Tumor 组作为参考反卷积 Visium 空间切片，定位并分析 **SPP1 巨噬细胞 (`SPP1_Macro`)** 在肿瘤组织中的空间分布与细胞邻域 (cell niche) 组成。

## 五步命令（WSL 下）

```bash
cd /mnt/e/workspace/SP00-SPP1-Niche-2026
pixi install                                                 # 初始化本地 pixi 环境
pixi run Rscript scripts/20260422_00_setup_env.R             # 装 spacexr + RcppML
pixi run Rscript scripts/20260422_01_build_tumor_reference.R # 构建 RCTD Reference
pixi run Rscript scripts/20260422_02_RCTD_MRQ.R              # MRQ 反卷积
pixi run Rscript scripts/20260422_03_visualize_SPP1_Macro.R  # 空间可视化
pixi run Rscript scripts/20260422_04_SPP1_niche_MRQ.R        # SPP1 niche 分析
```

---

## 运行环境

- **WSL (Ubuntu) + pixi 0.66+**：项目本地 pixi 环境隔离，不影响系统 R。
- pixi 频道：`conda-forge`, `bioconda`。
- 核心依赖 (pixi)：`r-base>=4.4, r-seurat>=5.1, r-qs, r-tidyverse, r-dbscan, r-pbapply, r-rhpcblasctl, r-harmony, r-ggsci, r-cowplot, r-matrix, r-plyr, r-remotes, bioconductor-complexheatmap`。
- conda-forge 暂无的两个 R 包由 `scripts/20260422_00_setup_env.R` 在 pixi 环境里自动安装：
  - [`spacexr`](https://github.com/dmcable/spacexr)：RCTD 反卷积主算法
  - [`RcppML`](https://github.com/zdebruine/RcppML)：NMF

## 数据路径（`data/paths.R` 统一管理）

| 变量 | 值 | 说明 |
|---|---|---|
| `sc_qs_path` | `/home/panyufei_01/projects/02_2025qsdata/20250106sample28_allcelltype_detailed.qs` | 单细胞 ref（Seurat v4.1.3，36684 × 103779，全 Tumor） |
| `sc_colors_rds` | `/home/panyufei_01/projects/02_2025qsdata/20251002sample28_colors.rds` | 与单细胞/论文一致的全局 cell type 色板，用于 Spatial 与 niche 出图（在既有 `Function/plot_theme.R` 中读入并匹配 celltype 名） |
| `SPACE_DIR` | `/mnt/e/workspace/SP00-CellNiche-2025/analysis_visium/Visium_data/Visium_HPV` | 旧项目的 6 张 Visium slide Seurat 5.1 qs 目录 |

## 目录结构

```
SP00-SPP1-Niche-2026/
├── README.md              # 本文件（项目目的/目录/环境/运行顺序）
├── pixi.toml              # 项目本地 pixi 环境声明
├── SP00-SPP1-Niche-2026.Rproj
├── .gitignore
│
├── Function/              # 复杂自定义函数（被 scripts 下 source）
│   ├── niche_visium.R     # CalNichMatrix / RunNMF（复用果子学）
│   ├── plot_theme.R        # 空间图主题、ggsave 与 `sc_colors_rds` 色板读取
│   └── simplify_celltype.R # detailed_celltype_simpleT → 15-18 类映射
│
├── scripts/               # 分析脚本（命名含日期 YYYYMMDD_序号_描述）
│   ├── 20260422_00_setup_env.R
│   ├── 20260422_01_build_tumor_reference.R
│   ├── 20260422_02_RCTD_MRQ.R
│   ├── 20260422_03_visualize_SPP1_Macro.R
│   └── 20260422_04_SPP1_niche_MRQ.R
│
├── data/                  # 路径声明与（可选）链接数据
│   └── paths.R
│
├── docs/                  # 项目规则与分析文档
│   └── project_plan.md
│
├── output/                # 最终结果
│   ├── figures/           # 最终图片（PNG/PDF）
│   └── tables/            # 最终表格（TSV）
│
└── tmp/                   # 可重算缓存 / 中间对象
    ├── objects/           # qs/rds 大对象
    ├── plot_data/         # 精修绘图数据
    └── logs/              # 运行日志
```

---

## 分析流程（渐进披露）

### Step 1 · 构建 Tumor 参考
- 读 `sc_qs_path` → 显式 `subset(group == "Tumor")`
- `detailed_celltype_simpleT` 经 `simplify_celltype()` 合并为 ~15-18 类（Ep1-Ep9→Epithelial，CD4/CD8 亚群合并；**Macro 5 亚型完整保留**）
- 每类 `downsample = 500` 细胞加速
- `spacexr::Reference()` → `tmp/objects/reference/tumor_RCTD_reference.qs`

### Step 2 · RCTD 反卷积 (MRQ)
- 读旧项目 `MRQ.Seurat_5.1.qs`，`nFeature_Spatial >= 500` 过滤
- `spacexr::create.RCTD()` + `run.RCTD(doublet_mode = "multi")`（Visium 标准）
- `RhpcBLASctl::blas_set_num_threads(8)`，`rctd@config$max_cores = 1`（果子学踩坑结论）
- weights 合并回 `seu@meta.data` → `tmp/objects/rctd/MRQ.Seurat.RCTD.qs`

### Step 3 · SPP1_Macro 与 SPP1 空间可视化
- 所有 celltype 权重批量 `SpatialFeaturePlot`
- 重点：`SPP1_Macro` 权重 vs `SPP1` 基因表达并列
- 英文标注、sci 风格、`dpi=600`，保存到 `output/figures/MRQ/`

### Step 4 · SPP1 为中心的 Cell Niche
- `SPP1_Macro >= 0.5` 的 spot 作为 query
- 邻域半径 r = 100/0.3 pixel（full-res Visium 约 84μm，果子学默认）
- `CalNichMatrix` → `RunNMF(k=5)` → FindNeighbors + FindClusters
- 空间高亮图 + cell composition 堆积柱状图（英文轴）

---

## 常见问题

- **`simplify_celltype()` 里的映射想自定义？** 直接编辑 `Function/simplify_celltype.R`，顶部有映射表注释。
- **想跑别的 slide？** 修改 `scripts/20260422_02_RCTD_MRQ.R` 顶部 `sample <- "MRQ"`。批量脚本留到跑通后再加。
- **系统已有 Seurat 4.x 冲突吗？** 不会。`pixi run` 用的是 `.pixi/envs/default/lib/R/library` 的独立库。

## 后续（流程跑通后再做）

- `20260422_05_RCTD_batch_all_slides.R`：批处理 QJF/PYY/ZF/ZMX/ZYY
- `20260422_06_SPP1_niche_across_slide.R`：跨切片 consensus 聚类
