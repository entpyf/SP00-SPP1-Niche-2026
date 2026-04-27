# -----------------------------------------------------------------------------
# 20260422_01_build_tumor_reference.R
# 从单细胞 Tumor 组构建 RCTD Reference
# Author: Yufei
# Date:   2026-04-22
#
# 流程：
#   1. 读 sc qs（Seurat v4.1.3，36684 × 103779，全部 group == "Tumor"）
#   2. 显式 `subset(group == "Tumor")`（语义防御，目前等价全选）
#   3. 将 detailed_celltype_simpleT 合并为 ~20 类（Macro 亚型保留）
#   4. 每类最多 downsample 500 细胞加速 Reference 构建
#   5. spacexr::Reference() 并保存 qs
#
# 输出：
#   output/reference/tumor_RCTD_reference.qs
#   output/reference/tumor_subset_downsampled.qs
#   output/reference/celltype_table.tsv
# -----------------------------------------------------------------------------

suppressPackageStartupMessages({
  library(Seurat)
  library(qs)
  library(tidyverse)
  library(spacexr)
})

source("data/paths.R")                  ## sc_qs_path, SPACE_DIR
source("Function/simplify_celltype.R")  ## simplify_celltype(), celltype_map

dir.create(file.path(OBJECT_DIR, "reference"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(TABLE_DIR, "rctd"), recursive = TRUE, showWarnings = FALSE)

# --------------------------- 1. 读入单细胞 ref ---------------------------
cat(sprintf("[read] %s\n", sc_qs_path))
ref <- qread(sc_qs_path)
cat(sprintf("[info] Seurat object: %d features x %d cells (version %s)\n",
            nrow(ref), ncol(ref), as.character(ref@version)))

# --------------------------- 2. Tumor 组过滤（显式） ---------------------
## 数据探查显示：本 ref 全部 group == "Tumor"，stopifnot 守护语义
stopifnot("group" %in% colnames(ref@meta.data))
stopifnot(all(ref$group == "Tumor"))
ref <- subset(ref, subset = group == "Tumor")
cat(sprintf("[filter] Tumor 组保留细胞数：%d\n", ncol(ref)))

# --------------------------- 3. celltype 粒度合并 ------------------------
stopifnot("detailed_celltype_simpleT" %in% colnames(ref@meta.data))

ref$celltype_rctd <- simplify_celltype(ref$detailed_celltype_simpleT)
ref$celltype_rctd <- factor(ref$celltype_rctd)

celltype_tab <- sort(table(ref$celltype_rctd), decreasing = TRUE)
cat("\n[celltype_rctd] 合并后的细胞类型分布：\n")
print(celltype_tab)

## 确认 SPP1_Macro 存在（niche 分析的核心）
if (!"SPP1_Macro" %in% levels(ref$celltype_rctd)) {
  stop("celltype_rctd 中没有 SPP1_Macro！请检查 simplify_celltype 映射。")
}

## 保存类表（table 对象 dimnames 为空，直接构造 tibble）
celltype_df <- tibble::tibble(
  celltype = names(celltype_tab),
  n_cells  = as.integer(celltype_tab)
)
write_tsv(celltype_df, file.path(TABLE_DIR, "rctd", "celltype_table.tsv"))

# --------------------------- 4. downsample ------------------------------
## 每类最多 500 细胞（果子学踩坑结论，加速 Reference 构建且足以 RCTD）
Idents(ref) <- "celltype_rctd"
set.seed(1024)
ref_ds <- subset(ref, downsample = 500)
cat(sprintf("\n[downsample] %d -> %d cells (max 500 per class)\n",
            ncol(ref), ncol(ref_ds)))

# --------------------------- 5. 构建 RCTD Reference ---------------------
## Seurat 5 API（slot 已废弃，用 layer）；对 v4 对象仍兼容
counts    <- GetAssayData(ref_ds, layer = "counts")
cluster   <- as.factor(Idents(ref_ds))
nUMI      <- ref_ds$nCount_RNA

cat("\n[RCTD] 正在构建 Reference ...\n")
reference <- spacexr::Reference(counts = counts,
                                cell_types = cluster,
                                nUMI = nUMI)

# --------------------------- 6. 保存 -----------------------------------
out_ref_qs    <- file.path(OBJECT_DIR, "reference", "tumor_RCTD_reference.qs")
out_subset_qs <- file.path(OBJECT_DIR, "reference", "tumor_subset_downsampled.qs")

qsave(reference, out_ref_qs)
qsave(ref_ds,    out_subset_qs)

cat(sprintf("\n[save] %s\n[save] %s\n[save] %s\n",
            out_ref_qs, out_subset_qs, file.path(TABLE_DIR, "rctd", "celltype_table.tsv")))
cat("\n[done] Reference 构建完成。\n")
