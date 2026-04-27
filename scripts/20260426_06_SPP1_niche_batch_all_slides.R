# -----------------------------------------------------------------------------
# 20260426_06_SPP1_niche_batch_all_slides.R
# 六张 Visium 切片统一运行 SPP1_Macro top10% + n_ring=1 niche 分析
# Author: Yufei
# Date:   2026-04-26
#
# 输入：
#   output/RCTD/{sample}.Seurat.RCTD.qs
#
# 输出：
#   output/niche/{sample}_SPP1_role_seurat.qs
#   output/niche/{sample}_SPP1_niche.qs
#   output/niche/{sample}_SPP1_niche_composition.tsv
#   output/plots_data/{sample}_SPP1_niche_plotdata.tsv
#   output/niche/SPP1_batch_niche_summary.tsv
# -----------------------------------------------------------------------------

suppressPackageStartupMessages({
  library(Seurat)
  library(qs)
  library(tidyverse)
  library(glue)
  library(patchwork)
  library(dbscan)
  library(RcppML)
})

source("data/paths.R")
source("Function/niche_visium.R")
source("Function/plot_theme.R")
source("Function/spp1_niche_pipeline.R")

samples <- c("QJF", "PYY", "MRQ", "ZF", "ZMX", "ZYY")

missing_rctd <- samples[!file.exists(file.path(OBJECT_DIR, "rctd", paste0(samples, ".Seurat.RCTD.qs")))]
if (length(missing_rctd) > 0) {
  stop("以下样本缺少 RCTD qs，请先运行 05 脚本: ", paste(missing_rctd, collapse = ", "))
}

summary_df <- purrr::map_dfr(
  samples,
  RunSPP1NicheForSample,
  quantile_cut = 0.9,
  abs_cut = NULL,
  n_ring = 1,
  nmf_k = 3,
  res_cluster = 0.5
)

dir.create(file.path(TABLE_DIR, "niche"), recursive = TRUE, showWarnings = FALSE)
write_tsv(summary_df, file.path(TABLE_DIR, "niche", "SPP1_batch_niche_summary.tsv"))
message("\n[save] ", file.path(TABLE_DIR, "niche", "SPP1_batch_niche_summary.tsv"))
message("[done] Batch SPP1 niche finished.")
