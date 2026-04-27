# -----------------------------------------------------------------------------
# 全局路径声明
# Author: Yufei
# Date:   2026-04-22
# 用法：在每个分析脚本顶部 `source("data/paths.R")`
# -----------------------------------------------------------------------------

# 单细胞参考（Seurat v4.1.3 对象；全部 group == "Tumor"，36684 × 103779）
sc_qs_path <- "/home/panyufei_01/projects/02_2025qsdata/20250106sample28_allcelltype_detailed.qs"

# 全课题统一 celltype/簇配色（与本项目 RCTD 简化后 celltype 名对上的部分会被优先使用）
sc_colors_rds <- "/home/panyufei_01/projects/02_2025qsdata/20251002sample28_colors.rds"

# 空间转录组 slide 所在目录（沿用旧项目 SP00-CellNiche-2025 的 Seurat 5.1 qs）
# 含 MRQ/PYY/QJF/ZF/ZMX/ZYY 六张 slide
SPACE_DIR <- "/mnt/e/workspace/SP00-CellNiche-2025/analysis_visium/Visium_data/Visium_HPV"

# 本项目运行目录（WSL 下），用于 setwd 兜底
PROJECT_DIR <- "/mnt/e/workspace/SP00-SPP1-Niche-2026"

# 结果目录规范：
# - output/figures: 最终图
# - output/tables : 最终表
# - tmp/objects   : 可重算的大对象（qs/rds）
# - tmp/plot_data : 精修绘图用缓存数据
FIGURE_DIR <- "output/figures"
TABLE_DIR <- "output/tables"
OBJECT_DIR <- "tmp/objects"
PLOT_DATA_DIR <- "tmp/plot_data"
