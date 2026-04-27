# -----------------------------------------------------------------------------
# 20260426_05_RCTD_batch_remaining_slides.R
# 对 QJF/PYY/ZF/ZMX/ZYY 批量进行 RCTD 反卷积
# Author: Yufei
# Date:   2026-04-26
#
# 输入：
#   output/reference/tumor_RCTD_reference.qs
#   SPACE_DIR/{sample}.Seurat_5.1.qs
#
# 输出：
#   output/RCTD/{sample}.Seurat.RCTD.qs
#   output/RCTD/{sample}.RCTD.rds
#   output/RCTD/batch_RCTD_summary.tsv
# -----------------------------------------------------------------------------

suppressPackageStartupMessages({
  library(Seurat)
  library(qs)
  library(tidyverse)
  library(glue)
  library(spacexr)
})

source("data/paths.R")

dir.create(file.path(OBJECT_DIR, "rctd"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(TABLE_DIR, "rctd"), recursive = TRUE, showWarnings = FALSE)

samples <- c("QJF", "PYY", "ZF", "ZMX", "ZYY")
reference_qs <- file.path(OBJECT_DIR, "reference", "tumor_RCTD_reference.qs")
reference <- qread(reference_qs)

run_rctd_one <- function(sample) {
  message("\n==============================")
  message("[sample] ", sample)
  message("==============================")

  space_qs <- file.path(SPACE_DIR, glue("{sample}.Seurat_5.1.qs"))
  out_seurat_qs <- file.path(OBJECT_DIR, "rctd", glue("{sample}.Seurat.RCTD.qs"))
  out_rctd_rds <- file.path(OBJECT_DIR, "rctd", glue("{sample}.RCTD.rds"))

  t0 <- Sys.time()
  seu.q <- qread(space_qs)
  raw_spots <- ncol(seu.q)

  # 旧版本 qs 里 VisiumV2 可能缺新 slot；更新后 subset / 绘图更稳。
  seu.q <- UpdateSeuratObject(seu.q)
  seu.q <- subset(seu.q, subset = nFeature_Spatial >= 500)
  filtered_spots <- ncol(seu.q)

  coords <- GetTissueCoordinates(seu.q)[, c("x", "y")]
  nUMI <- seu.q$nCount_Spatial
  counts <- LayerData(seu.q, layer = "counts")
  query <- SpatialRNA(coords = coords, counts = counts, nUMI = nUMI)

  rctd <- create.RCTD(query, reference, max_cores = 8)
  RhpcBLASctl::blas_set_num_threads(8)
  rctd@config$max_cores <- 1

  rctd.res <- run.RCTD(rctd, doublet_mode = "multi")
  saveRDS(rctd.res, out_rctd_rds)

  weights <- do.call(rbind, lapply(rctd.res@results, function(x) x$all_weights)) |>
    as.data.frame()
  rownames(weights) <- colnames(seu.q)

  seu.q <- AddMetaData(seu.q, metadata = weights)
  seu.q@misc$rctd_celltypes <- colnames(weights)
  qsave(seu.q, out_seurat_qs)

  elapsed_min <- as.numeric(difftime(Sys.time(), t0, units = "mins"))
  message(sprintf("[done] %s: %d -> %d spots, %.1f min",
                  sample, raw_spots, filtered_spots, elapsed_min))

  tibble(
    sample = sample,
    raw_spots = raw_spots,
    filtered_spots = filtered_spots,
    n_celltypes = length(colnames(weights)),
    elapsed_min = elapsed_min,
    seurat_qs = out_seurat_qs,
    rctd_rds = out_rctd_rds
  )
}

summary_df <- purrr::map_dfr(samples, run_rctd_one)
write_tsv(summary_df, file.path(TABLE_DIR, "rctd", "batch_RCTD_summary.tsv"))

message("\n[save] ", file.path(TABLE_DIR, "rctd", "batch_RCTD_summary.tsv"))
message("[done] Batch RCTD finished.")
