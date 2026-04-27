# -----------------------------------------------------------------------------
# 20260426_07_SPP1_niche_consensus_across_slides.R
# 跨切片 SPP1_Macro niche consensus clustering
# Author: Yufei
# Date:   2026-04-26
#
# 参考果子学 Visium_03_cell_niche_across_slide.Rmd：
#   1. 每张切片内先得到局部 SPP1_N*
#   2. 计算每个局部 niche 的平均邻域组成
#   3. 按切片背景 celltype fraction 做 enrichment 校正
#   4. 对局部 niche profiles 做相关矩阵 + 层次聚类，cutree(k=3)
#   5. 把 consensus label 写回每张切片对象并出图
# -----------------------------------------------------------------------------

suppressPackageStartupMessages({
  library(Seurat)
  library(qs)
  library(tidyverse)
  library(glue)
  library(ComplexHeatmap)
  library(circlize)
})

source("data/paths.R")
source("Function/plot_theme.R")

samples <- c("QJF", "PYY", "MRQ", "ZF", "ZMX", "ZYY")
consensus_k <- 3
out_dir <- file.path(OBJECT_DIR, "consensus")
fig_dir <- file.path(FIGURE_DIR, "consensus")
tab_dir <- file.path(TABLE_DIR, "consensus")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(tab_dir, recursive = TRUE, showWarnings = FALSE)

missing_niche <- samples[!file.exists(file.path(OBJECT_DIR, "niche", paste0(samples, "_SPP1_niche.qs")))]
if (length(missing_niche) > 0) {
  stop("以下样本缺少 niche qs，请先运行 06 脚本: ", paste(missing_niche, collapse = ", "))
}

# -----------------------------------------------------------------------------
# 1. 局部 SPP1_N* 平均邻域组成 + 背景校正
# -----------------------------------------------------------------------------
profile_list <- list()
profile_bg_list <- list()
local_summary <- list()

for (sample in samples) {
  message("[read] ", sample)
  seu_all <- qread(file.path(OBJECT_DIR, "niche", sprintf("%s_SPP1_role_seurat.qs", sample)))
  seu_spp1 <- qread(file.path(OBJECT_DIR, "niche", sprintf("%s_SPP1_niche.qs", sample)))

  celltypes <- seu_all@misc$rctd_celltypes
  niche_mat_norm <- seu_spp1@misc$niche_matrix_norm
  stopifnot(all(celltypes %in% colnames(niche_mat_norm)))

  Idents(seu_spp1) <- "SPP1_niche"
  cells_by_niche <- CellsByIdentities(seu_spp1)

  local_profile <- sapply(cells_by_niche, function(cc) {
    colMeans(niche_mat_norm[cc, celltypes, drop = FALSE])
  })
  local_profile <- as.matrix(local_profile)
  colnames(local_profile) <- paste0(sample, "_", colnames(local_profile))

  # 切片背景：该样本所有 spot 的 RCTD celltype 权重组成
  bg <- colSums(seu_all@meta.data[, celltypes, drop = FALSE])
  bg <- bg / sum(bg)
  bg <- bg[celltypes]

  # 背景校正：局部组成 / 全片背景组成，再对列归一，强调相对富集模式
  bg_profile <- apply(local_profile, 2, function(x) {
    z <- x / bg
    z / sum(z)
  })
  bg_profile <- as.matrix(bg_profile)

  profile_list[[sample]] <- local_profile
  profile_bg_list[[sample]] <- bg_profile
  local_summary[[sample]] <- tibble(
    sample = sample,
    local_niche = names(cells_by_niche),
    local_id = paste0(sample, "_", names(cells_by_niche)),
    n_spots = as.integer(sapply(cells_by_niche, length))
  )
}

profile_raw <- do.call(cbind, profile_list)
profile_bg <- do.call(cbind, profile_bg_list)
local_summary_df <- bind_rows(local_summary)

write.table(profile_raw,
            file = file.path(tab_dir, "SPP1_local_niche_profile_raw.tsv"),
            sep = "\t", quote = FALSE, col.names = NA)
write.table(profile_bg,
            file = file.path(tab_dir, "SPP1_local_niche_profile_bg_corrected.tsv"),
            sep = "\t", quote = FALSE, col.names = NA)
write_tsv(local_summary_df, file.path(tab_dir, "SPP1_local_niche_summary.tsv"))

# -----------------------------------------------------------------------------
# 2. 相关矩阵 + consensus clustering
# -----------------------------------------------------------------------------
cor_mat <- cor(profile_bg, method = "pearson", use = "pairwise.complete.obs")
cor_mat[is.na(cor_mat)] <- 0

ht <- Heatmap(
  cor_mat,
  name = "PCC",
  border = TRUE,
  column_title = "SPP1 local niche similarity (background-corrected)",
  row_title = "Local niche",
  cluster_rows = TRUE,
  cluster_columns = TRUE
)

png(file.path(fig_dir, "SPP1_consensus_correlation_heatmap.png"),
    width = 2400, height = 2200, res = 300)
ht_drawn <- draw(ht)
dev.off()

pdf(file.path(fig_dir, "SPP1_consensus_correlation_heatmap.pdf"),
    width = 8, height = 7)
ht_drawn <- draw(ht)
dev.off()

tree <- column_dend(ht_drawn)
ind <- cutree(as.hclust(tree), k = consensus_k)[order.dendrogram(tree)]
mapping <- tibble(
  local_id = names(ind),
  consensus_id_numeric = as.integer(ind),
  consensus_niche = paste0("SPP1_C", ind)
) |>
  left_join(local_summary_df, by = "local_id") |>
  select(sample, local_niche, local_id, n_spots, consensus_niche, consensus_id_numeric) |>
  arrange(consensus_niche, sample, local_niche)

write_tsv(mapping, file.path(tab_dir, "SPP1_consensus_mapping.tsv"))

# -----------------------------------------------------------------------------
# 3. Consensus 组成：用 raw fraction 按 local niche spot 数加权平均
# -----------------------------------------------------------------------------
consensus_profile_list <- lapply(split(mapping, mapping$consensus_niche), function(mp) {
  cols <- mp$local_id
  weights <- mp$n_spots / sum(mp$n_spots)
  as.numeric(profile_raw[, cols, drop = FALSE] %*% weights)
})
consensus_profiles <- do.call(cbind, consensus_profile_list)
rownames(consensus_profiles) <- rownames(profile_raw)
colnames(consensus_profiles) <- names(consensus_profile_list)

write.table(consensus_profiles,
            file = file.path(tab_dir, "SPP1_consensus_composition.tsv"),
            sep = "\t", quote = FALSE, col.names = NA)

macro_order <- intersect(c("SPP1_Macro", "KRT_Macro", "VCAN_Macro",
                           "CCL18_Macro", "IL32_Macro"), rownames(consensus_profiles))
row_order <- c(macro_order, setdiff(rownames(consensus_profiles), macro_order))
keep_cutoff <- 0.01
keep_types <- row_order[apply(consensus_profiles[row_order, , drop = FALSE], 1, max) >= keep_cutoff]
merged <- rbind(
  consensus_profiles[keep_types, , drop = FALSE],
  Other = colSums(consensus_profiles[setdiff(row_order, keep_types), , drop = FALSE])
)
rest <- setdiff(rownames(merged), c(macro_order, "Other"))
rest <- rest[order(-rowSums(merged[rest, , drop = FALSE]))]
row_final <- c(intersect(macro_order, rownames(merged)), rest, "Other")
merged <- merged[row_final, , drop = FALSE]

color_book <- read_sample28_colors(sc_colors_rds)

plot_df <- merged |>
  as.data.frame() |>
  rownames_to_column("celltype") |>
  pivot_longer(-celltype, names_to = "consensus_niche", values_to = "fraction") |>
  mutate(celltype = factor(celltype, levels = row_final))

palette_ct <- palette_celltype_stack(row_final, color_book, other = "grey70")

p_comp <- ggplot(plot_df, aes(consensus_niche, fraction, fill = celltype)) +
  geom_col(color = "white", linewidth = 0.15) +
  scale_y_continuous(labels = scales::percent_format(accuracy = 1),
                     expand = expansion(mult = c(0, 0.02))) +
  scale_fill_manual(values = palette_ct) +
  labs(
    x = "SPP1 consensus niche",
    y = "Fraction of cell types",
    fill = sprintf("Cell type\n(>=%.0f%%)", 100 * keep_cutoff),
    title = "SPP1 consensus niche composition"
  ) +
  theme_classic(base_size = 13) +
  theme(
    axis.text = element_text(color = "black"),
    plot.title = element_text(hjust = 0.5, face = "bold"),
    legend.title = element_text(face = "bold")
  )
ggsave(file.path(fig_dir, "SPP1_consensus_composition.png"),
       p_comp, width = 8, height = 6, units = "in", dpi = 600, bg = "white")
ggsave(file.path(fig_dir, "SPP1_consensus_composition.pdf"),
       p_comp, width = 8, height = 6, units = "in", device = cairo_pdf)

# -----------------------------------------------------------------------------
# 4. 写回每张切片对象 + 空间图
# -----------------------------------------------------------------------------
cons_labels <- paste0("SPP1_C", seq_len(consensus_k))
cons_cs <- colors_for_group_labels(cons_labels, color_book)
cons_colors <- c(cons_cs, Other = "grey88")

for (sample_id in samples) {
  mp <- mapping |> filter(.data$sample == sample_id)

  seu_all <- qread(file.path(OBJECT_DIR, "niche", sprintf("%s_SPP1_role_seurat.qs", sample_id)))
  seu_spp1 <- qread(file.path(OBJECT_DIR, "niche", sprintf("%s_SPP1_niche.qs", sample_id)))

  map_vec <- setNames(mp$consensus_niche, mp$local_niche)
  seu_spp1$SPP1_consensus <- unname(map_vec[as.character(seu_spp1$SPP1_niche)])

  seu_all$SPP1_consensus <- "Other"
  shared <- intersect(rownames(seu_spp1@meta.data), rownames(seu_all@meta.data))
  seu_all@meta.data[shared, "SPP1_consensus"] <- seu_spp1$SPP1_consensus[match(shared, rownames(seu_spp1@meta.data))]
  seu_all$SPP1_consensus <- factor(seu_all$SPP1_consensus,
                                   levels = c(names(cons_colors)[names(cons_colors) != "Other"], "Other"))

  qsave(seu_all, file.path(out_dir, sprintf("%s_SPP1_consensus_role_seurat.qs", sample_id)))
  qsave(seu_spp1, file.path(out_dir, sprintf("%s_SPP1_consensus.qs", sample_id)))

  p_sp <- plot_spatial_factor(
    seu_all,
    group_by = "SPP1_consensus",
    colors_named = cons_colors,
    title = sprintf("%s: SPP1 consensus niche", sample_id),
    legend_title = "Consensus",
    pt.size.factor = 4.5,
    image.alpha = 0.55
  )
  sample_plot_dir <- file.path(FIGURE_DIR, sample_id)
  dir.create(sample_plot_dir, recursive = TRUE, showWarnings = FALSE)
  save_fig(p_sp, file.path(sample_plot_dir, "SPP1_consensus_spatial_map"),
           width = 7.5, height = 7)
}

# -----------------------------------------------------------------------------
# 5. Summary
# -----------------------------------------------------------------------------
cons_summary <- mapping |>
  group_by(consensus_niche) |>
  summarise(
    n_local_niches = n(),
    n_spots = sum(n_spots),
    samples = paste(sort(unique(sample)), collapse = ","),
    local_ids = paste(local_id, collapse = ";"),
    .groups = "drop"
  )
write_tsv(cons_summary, file.path(tab_dir, "SPP1_consensus_summary.tsv"))

message("[done] SPP1 consensus clustering finished.")
message("[save] ", file.path(tab_dir, "SPP1_consensus_mapping.tsv"))
message("[save] ", file.path(tab_dir, "SPP1_consensus_summary.tsv"))
