# -----------------------------------------------------------------------------
# 20260422_02_RCTD_MRQ.R
# 用 spacexr::RCTD 对 MRQ 这张 Visium 切片做反卷积
# Author: Yufei
# Date:   2026-04-22
#
# 要点（沿用果子学踩坑结论）：
#   - doublet_mode = "multi"（Visium 标准，每个 spot 允许多细胞类型混合）
#   - RCTD 内部矩阵分解会隐式并行，要求 rctd@config$max_cores = 1
#     线程控制交给 RhpcBLASctl::blas_set_num_threads(8)
#
# 输入：
#   output/reference/tumor_RCTD_reference.qs
#   SPACE_DIR/MRQ.Seurat_5.1.qs
# 输出：
#   output/RCTD/MRQ.Seurat.RCTD.qs        # 空间 Seurat 附带 RCTD 权重到 meta.data
#   output/RCTD/MRQ.RCTD.rds              # 原始 RCTD 结果对象（便于后续调试）
# -----------------------------------------------------------------------------

suppressPackageStartupMessages({
  library(Seurat)
  library(qs)
  library(tidyverse)
  library(glue)
  library(spacexr)
})

source("data/paths.R")   ## SPACE_DIR, etc.

dir.create(file.path(OBJECT_DIR, "rctd"), recursive = TRUE, showWarnings = FALSE)

sample         <- "MRQ"
reference_qs   <- file.path(OBJECT_DIR, "reference", "tumor_RCTD_reference.qs")
space_qs       <- file.path(SPACE_DIR, glue("{sample}.Seurat_5.1.qs"))
out_seurat_qs  <- file.path(OBJECT_DIR, "rctd", glue("{sample}.Seurat.RCTD.qs"))
out_rctd_rds   <- file.path(OBJECT_DIR, "rctd", glue("{sample}.RCTD.rds"))

# --------------------------- 1. 载入参考与查询 ---------------------------
cat(sprintf("[read] reference: %s\n", reference_qs))
reference <- qread(reference_qs)

cat(sprintf("[read] Visium   : %s\n", space_qs))
seu.q <- qread(space_qs)
## 旧版本 qs 里 VisiumV2 缺 coords_x_orientation slot（Seurat 5.4 新加），
## UpdateSeuratObject 会补齐默认值，之后 subset() 才不报错
seu.q <- UpdateSeuratObject(seu.q)
cat(sprintf("[info] Visium raw spots: %d\n", ncol(seu.q)))

## 按果子学做法，过滤低质量 spot
seu.q <- subset(seu.q, subset = nFeature_Spatial >= 500)
cat(sprintf("[filter] nFeature_Spatial >= 500 后: %d spots\n", ncol(seu.q)))

# --------------------------- 2. 构建 SpatialRNA --------------------------
coords <- GetTissueCoordinates(seu.q)[, c("x", "y")]
nUMI   <- seu.q$nCount_Spatial
counts <- LayerData(seu.q, layer = "counts")       ## Seurat 5 API

query <- SpatialRNA(coords = coords, counts = counts, nUMI = nUMI)

# --------------------------- 3. RCTD ------------------------------------
cat("\n[RCTD] create.RCTD ...\n")
rctd <- create.RCTD(query, reference, max_cores = 8)

## 控制并发：RCTD 内部矩阵运算已多线程，外层 max_cores 必须 1
RhpcBLASctl::blas_set_num_threads(8)
rctd@config$max_cores <- 1

cat("[RCTD] run.RCTD doublet_mode = 'multi' (Visium 标准) ...\n")
t0 <- Sys.time()
rctd.res <- run.RCTD(rctd, doublet_mode = "multi")
cat(sprintf("[RCTD] 耗时: %.1f min\n",
            as.numeric(difftime(Sys.time(), t0, units = "mins"))))

saveRDS(rctd.res, out_rctd_rds)

# --------------------------- 4. weights 挂回 meta.data -------------------
## 每个 spot 是一个 $all_weights 向量（长度 = celltype 数）
stopifnot(length(rctd.res@results) == ncol(seu.q))

weights <- do.call(rbind, lapply(rctd.res@results, function(x) x$all_weights)) |>
  as.data.frame()
rownames(weights) <- colnames(seu.q)

## 避免与原 meta.data 列名冲突
dup <- intersect(colnames(weights), colnames(seu.q@meta.data))
if (length(dup) > 0) {
  warning("与原 meta.data 重名的 celltype 列将被覆盖: ",
          paste(dup, collapse = ", "))
}

seu.q <- AddMetaData(seu.q, metadata = weights)

## 额外记录 RCTD 的细胞类型名（方便后续脚本 source 时使用）
rctd_celltypes <- colnames(weights)
seu.q@misc$rctd_celltypes <- rctd_celltypes
cat(sprintf("\n[RCTD] 写入权重列 (%d celltypes): %s\n",
            length(rctd_celltypes), paste(rctd_celltypes, collapse = ", ")))

# --------------------------- 5. 保存 ------------------------------------
qsave(seu.q, out_seurat_qs)
cat(sprintf("\n[save] %s\n[save] %s\n", out_seurat_qs, out_rctd_rds))
cat("\n[done] RCTD 反卷积完成。\n")
