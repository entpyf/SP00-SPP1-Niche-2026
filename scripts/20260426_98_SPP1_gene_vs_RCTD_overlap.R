# -----------------------------------------------------------------------------
# 20260426_98_SPP1_gene_vs_RCTD_overlap.R
# 计算 SPP1 基因表达阳性 spot 与 RCTD SPP1_Macro 富集 spot 的一致性
# 只算数据，不做可视化
# Author: Yufei
# Date:   2026-04-26
#
# 输入：output/plots_data/MRQ_plot_widedata.tsv (含 SPP1_expr + SPP1_Macro 权重)
# 输出：output/plots_data/MRQ_SPP1_gene_vs_RCTD_summary.tsv
# -----------------------------------------------------------------------------

suppressPackageStartupMessages({
  library(tidyverse)
  library(glue)
})

source("data/paths.R")

sample <- "MRQ"
in_tsv <- file.path(PLOT_DATA_DIR, glue("{sample}_plot_widedata.tsv"))
out_tsv <- file.path(PLOT_DATA_DIR, glue("{sample}_SPP1_gene_vs_RCTD_summary.tsv"))

df <- read_tsv(in_tsv, show_col_types = FALSE) |>
  mutate(SPP1_gene_pos = SPP1_expr > 0)

n_total <- nrow(df)
g_pos   <- df$SPP1_gene_pos
m_pos   <- df$SPP1_Macro > 0

# ----------------------------------------------------------------------
# 1. 基线分布
# ----------------------------------------------------------------------
cat(sprintf("Total spots: %d\n", n_total))
cat(sprintf("SPP1 gene > 0       : %4d (%.1f%%)\n",
            sum(g_pos), 100 * mean(g_pos)))
cat(sprintf("SPP1_Macro RCTD > 0 : %4d (%.1f%%)  [概率反卷积特性，几乎 100%%]\n",
            sum(m_pos), 100 * mean(m_pos)))

# ----------------------------------------------------------------------
# 2. 整体相关性
# ----------------------------------------------------------------------
pcc <- cor(df$SPP1_expr, df$SPP1_Macro, method = "pearson")
scc <- cor(df$SPP1_expr, df$SPP1_Macro, method = "spearman")
cat(sprintf("\nCorrelation (all 743 spots):  Pearson r = %.3f, Spearman = %.3f\n",
            pcc, scc))

# ----------------------------------------------------------------------
# 3. Top-quantile 重叠（合理口径）
#    RCTD 几乎所有 spot 权重 >0，"裸 >0" 比较无意义；
#    用 top-N% spot 与"基因 >0"做集合比较
# ----------------------------------------------------------------------
qs_levels <- c(0.7, 0.8, 0.9, 0.95)
ov_df <- map_dfr(qs_levels, function(qcut) {
  cut_g <- quantile(df$SPP1_expr,  qcut, na.rm = TRUE)
  cut_m <- quantile(df$SPP1_Macro, qcut, na.rm = TRUE)
  set_g <- df$SPP1_expr  >= cut_g & df$SPP1_expr  > 0
  set_m <- df$SPP1_Macro >= cut_m & df$SPP1_Macro > 0
  inter <- sum(set_g & set_m)
  union_ <- sum(set_g | set_m)
  tibble(
    quantile_cut = sprintf("top-%d%%", round(100 * (1 - qcut))),
    n_gene_top   = sum(set_g),
    n_RCTD_top   = sum(set_m),
    intersect    = inter,
    union        = union_,
    jaccard      = round(inter / union_, 3),
    precision    = round(inter / sum(set_m), 3),   # RCTD top 中也是 gene+ 的比例
    sensitivity  = round(inter / sum(set_g), 3)    # gene+ 中也在 RCTD top 的比例
  )
})
cat("\n=== Top-quantile overlap ===\n")
print(ov_df)
write_tsv(ov_df, out_tsv)

# ----------------------------------------------------------------------
# 4. 一句话结论（默认 top-10% 口径，niche 分析阈值）
# ----------------------------------------------------------------------
row10 <- ov_df[ov_df$quantile_cut == "top-10%", ]
cat(sprintf(
  "\n[result] Top-10%% RCTD spot 中 %d/%d (%.1f%%) 同时有 SPP1 基因表达；",
  row10$intersect, row10$n_RCTD_top, 100 * row10$precision))
cat(sprintf(
  "\n         SPP1 gene+ spot 中 %d/%d (%.1f%%) 也在 RCTD top-10%%；Jaccard = %.3f\n",
  row10$intersect, row10$n_gene_top, 100 * row10$sensitivity, row10$jaccard))
