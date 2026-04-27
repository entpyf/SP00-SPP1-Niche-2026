# -----------------------------------------------------------------------------
# 20260422_99_compare_with_old.R
# 对比"本项目 (Tumor ref)"与"旧项目 (RRP ref)"的 RCTD 结果 on MRQ
# Author: Yufei
# Date:   2026-04-22
# -----------------------------------------------------------------------------

suppressPackageStartupMessages({
  library(Seurat); library(qs); library(tidyverse); library(glue)
  library(patchwork)
})

source("data/paths.R")

old_qs <- file.path(SPACE_DIR, "MRQ.Seurat_5.3.RCTD.qs")
new_qs <- file.path(OBJECT_DIR, "rctd", "MRQ.Seurat.RCTD.qs")
plot_dir <- file.path(FIGURE_DIR, "MRQ")
dir.create(plot_dir, recursive = TRUE, showWarnings = FALSE)

old <- qread(old_qs) |> UpdateSeuratObject()
new <- qread(new_qs)

common  <- intersect(colnames(old), colnames(new))
old_ct  <- setdiff(colnames(old@meta.data),
                   c("orig.ident","nCount_Spatial","nFeature_Spatial",
                     "sample","slide","seurat_clusters"))
new_ct  <- new@misc[["rctd_celltypes"]]
cross_ct <- intersect(old_ct, new_ct)

# --------------------------- 1. SPP1_Macro 散点图 ----------------------
spp1_old <- old@meta.data[common, "SPP1_Macro"]
spp1_new <- new@meta.data[common, "SPP1_Macro"]

pc <- cor(spp1_old, spp1_new, method = "pearson")
sc <- cor(spp1_old, spp1_new, method = "spearman")

scatter_df <- tibble(
  spot    = common,
  old_RRP = spp1_old,
  new_Tumor = spp1_new
)

p_sc <- ggplot(scatter_df, aes(old_RRP, new_Tumor)) +
  geom_abline(slope = 1, intercept = 0, linetype = 2, color = "grey60") +
  geom_point(alpha = 0.5, size = 1, color = "#3C5488") +
  geom_smooth(method = "lm", formula = y ~ x, color = "#E64B35",
              linewidth = 0.6, se = FALSE) +
  labs(x = "SPP1_Macro weight (old, RRP reference)",
       y = "SPP1_Macro weight (new, Tumor reference)",
       title = sprintf("MRQ  SPP1_Macro weight, old vs new\nPearson r = %.3f  Spearman r = %.3f",
                       pc, sc)) +
  theme_classic(base_size = 13) +
  theme(axis.text = element_text(color = "black"),
        plot.title = element_text(hjust = 0.5, face = "bold"))
ggsave(file.path(plot_dir, "compare_SPP1_scatter_old_vs_new.png"), p_sc,
       width = 6, height = 6, units = "in", dpi = 600, bg = "white")

# --------------------------- 2. 空间分布并列 ---------------------------
p_old <- SpatialFeaturePlot(old, features = "SPP1_Macro",
                            image.scale = "hires", pt.size.factor = 2) +
  ggtitle("Old: RRP reference") +
  theme(plot.title = element_text(hjust = 0.5, face = "bold"))
p_new <- SpatialFeaturePlot(new, features = "SPP1_Macro",
                            image.scale = "hires", pt.size.factor = 2) +
  ggtitle("New: Tumor reference") +
  theme(plot.title = element_text(hjust = 0.5, face = "bold"))

p_side <- (p_old | p_new) +
  plot_annotation(title = glue("MRQ SPP1_Macro spatial weight: old RRP ref vs new Tumor ref"),
                  theme  = theme(plot.title = element_text(hjust = 0.5,
                                                           face = "bold", size = 15)))
ggsave(file.path(plot_dir, "compare_SPP1_spatial_old_vs_new.png"), p_side,
       width = 13, height = 6, units = "in", dpi = 600, bg = "white")

# --------------------------- 3. 9 个共同 celltype 相关性 ----------------
cor_df <- map_dfr(cross_ct, function(ct) {
  x <- old@meta.data[common, ct]; y <- new@meta.data[common, ct]
  if (sd(x) == 0 || sd(y) == 0) return(NULL)
  tibble(celltype = ct,
         pearson = cor(x,y,method = "pearson"),
         spearman = cor(x,y,method = "spearman"),
         mean_old = mean(x), mean_new = mean(y))
}) |>
  arrange(desc(spearman)) |>
  mutate(celltype = factor(celltype, levels = celltype))

p_bar <- cor_df |>
  pivot_longer(c(pearson, spearman), names_to = "method", values_to = "rho") |>
  ggplot(aes(celltype, rho, fill = method)) +
  geom_col(position = position_dodge(0.8), width = 0.7) +
  geom_hline(yintercept = 0, color = "grey30") +
  scale_fill_manual(values = c(pearson = "#E64B35", spearman = "#3C5488")) +
  coord_cartesian(ylim = c(-0.1, 1)) +
  labs(x = NULL, y = "Correlation (old vs new)",
       title = "RCTD weight consistency across 9 shared cell types") +
  theme_classic(base_size = 12) +
  theme(axis.text.x = element_text(angle = 30, hjust = 1, color = "black"),
        axis.text.y = element_text(color = "black"),
        plot.title  = element_text(hjust = 0.5, face = "bold"))
ggsave(file.path(plot_dir, "compare_celltype_correlation.png"), p_bar,
       width = 8, height = 5, units = "in", dpi = 600, bg = "white")

# --------------------------- 4. 汇总 TSV -------------------------------
dir.create(file.path(TABLE_DIR, "rctd"), recursive = TRUE, showWarnings = FALSE)
write_tsv(cor_df, file.path(TABLE_DIR, "rctd", "compare_old_vs_new_correlation.tsv"))

cat("[done] comparison outputs:\n")
cat("  - output/plots/MRQ/compare_SPP1_scatter_old_vs_new.png\n")
cat("  - output/plots/MRQ/compare_SPP1_spatial_old_vs_new.png\n")
cat("  - output/plots/MRQ/compare_celltype_correlation.png\n")
cat("  - output/RCTD/compare_old_vs_new_correlation.tsv\n")
