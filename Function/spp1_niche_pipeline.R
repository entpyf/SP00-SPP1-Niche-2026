# -----------------------------------------------------------------------------
# spp1_niche_pipeline.R
# 单个 Visium 样本的 SPP1_Macro niche 分析与绘图封装
# Author: Yufei
# Date:   2026-04-26
#
# 复杂流程放在 Function 中，脚本只负责传入样本列表与路径。
# -----------------------------------------------------------------------------

RunSPP1NicheForSample <- function(sample,
                                  quantile_cut = 0.9,
                                  abs_cut = NULL,
                                  n_ring = 1,
                                  nmf_k = 3,
                                  res_cluster = 0.5,
                                  rctd_dir = file.path(OBJECT_DIR, "rctd"),
                                  niche_dir = file.path(OBJECT_DIR, "niche"),
                                  plot_root = FIGURE_DIR,
                                  data_dir = PLOT_DATA_DIR,
                                  table_dir = file.path(TABLE_DIR, "niche")) {
  dir.create(niche_dir, recursive = TRUE, showWarnings = FALSE)
  dir.create(data_dir, recursive = TRUE, showWarnings = FALSE)
  dir.create(table_dir, recursive = TRUE, showWarnings = FALSE)
  plot_dir <- file.path(plot_root, sample)
  dir.create(plot_dir, recursive = TRUE, showWarnings = FALSE)

  in_qs <- file.path(rctd_dir, sprintf("%s.Seurat.RCTD.qs", sample))
  message("\n==============================")
  message("[SPP1 niche] ", sample)
  message("==============================")
  seu <- qs::qread(in_qs) |> Seurat::UpdateSeuratObject()
  celltypes <- seu@misc$rctd_celltypes
  stopifnot("SPP1_Macro" %in% celltypes)

  # ---- SPP1 中心 spot：SPP1_Macro top-10% 且 >0 ----
  w_spp1 <- seu@meta.data[["SPP1_Macro"]]
  cut_value <- if (!is.null(abs_cut)) abs_cut else stats::quantile(w_spp1, quantile_cut)
  query.cells <- rownames(seu@meta.data)[w_spp1 >= cut_value & w_spp1 > 0]
  fallback_used <- FALSE
  if (length(query.cells) < 10) {
    fallback <- sort(w_spp1, decreasing = TRUE)[min(20, length(w_spp1))]
    query.cells <- rownames(seu@meta.data)[w_spp1 >= fallback & w_spp1 > 0]
    fallback_used <- TRUE
    cut_value <- fallback
  }
  message(sprintf("[query] %d/%d SPP1 centers (cut=%.5f)",
                  length(query.cells), ncol(seu), cut_value))

  # ---- Visium 1-ring 半径估计 ----
  coords_all <- Seurat::GetTissueCoordinates(seu)[, c("x", "y")]
  rad <- estimate_visium_radius(coords_all, n_ring = n_ring)
  r_pixel <- rad$r_pixel
  message("[radius] ", rad$summary_str)

  # ---- niche matrix + NMF + 聚类 ----
  niche <- CalNichMatrix(
    seu,
    query.cells = query.cells,
    r = r_pixel,
    anno_col = celltypes,
    return_neighbors = TRUE
  )
  mean_neighbors <- mean(sapply(niche$neighbors, length))
  unique_neighbors <- length(setdiff(unique(unlist(niche$neighbors)), query.cells))
  message(sprintf("[niche] mean neighbors/query = %.1f; unique neighbors = %d",
                  mean_neighbors, unique_neighbors))

  nmf <- RunNMF(niche$niche.mat.norm, k = nmf_k)
  seu.spp1 <- subset(seu, cells = query.cells)
  seu.spp1[["nmf"]] <- Seurat::CreateDimReducObject(
    embeddings = nmf$W,
    key = "factor_",
    assay = Seurat::DefaultAssay(seu.spp1)
  )
  k_param <- min(10, max(2, length(query.cells) - 1))
  seu.spp1 <- Seurat::FindNeighbors(
    seu.spp1,
    reduction = "nmf",
    dims = seq_len(nmf_k),
    k.param = k_param,
    verbose = FALSE
  )
  seu.spp1 <- Seurat::FindClusters(
    seu.spp1,
    resolution = res_cluster,
    cluster.name = "SPP1_niche",
    verbose = FALSE
  )
  seu.spp1$SPP1_niche <- factor(paste0("SPP1_N", seu.spp1$SPP1_niche))
  local_niche_count <- length(levels(seu.spp1$SPP1_niche))
  message("[cluster] ", paste(capture.output(print(table(seu.spp1$SPP1_niche))),
                              collapse = " "))

  # ---- 写回主对象标签 ----
  all_nbr <- unique(unlist(niche$neighbors))
  all_nbr <- setdiff(all_nbr, query.cells)
  role_vec <- rep("Other", ncol(seu))
  names(role_vec) <- colnames(seu)
  role_vec[all_nbr] <- "Neighbor"
  role_vec[query.cells] <- "SPP1_center"
  seu$SPP1_role <- factor(role_vec, levels = c("SPP1_center", "Neighbor", "Other"))

  seu$SPP1_niche <- NA_character_
  seu@meta.data[rownames(seu.spp1@meta.data), "SPP1_niche"] <- as.character(seu.spp1$SPP1_niche)
  seu$SPP1_niche <- factor(seu$SPP1_niche, levels = levels(seu.spp1$SPP1_niche), exclude = NULL)

  seu@misc$niche_matrix <- niche$niche.mat
  seu@misc$niche_matrix_norm <- niche$niche.mat.norm
  seu@misc$nmf_H <- nmf$H
  seu@misc$nmf_W <- nmf$W
  seu@misc$neighbors <- niche$neighbors
  seu@misc$query_cells <- query.cells
  seu@misc$n_ring <- n_ring
  seu@misc$r_pixel <- r_pixel

  seu.spp1@misc$niche_matrix <- niche$niche.mat
  seu.spp1@misc$niche_matrix_norm <- niche$niche.mat.norm
  seu.spp1@misc$nmf_H <- nmf$H
  seu.spp1@misc$neighbors <- niche$neighbors
  seu.spp1@misc$n_ring <- n_ring
  seu.spp1@misc$r_pixel <- r_pixel

  # ---- 绘图数据 + niche composition ----
  plot_df <- tibble::tibble(
    sample = sample,
    spot = rownames(coords_all),
    x = coords_all$x,
    y = coords_all$y,
    SPP1_Macro = w_spp1,
    SPP1_role = as.character(seu$SPP1_role),
    SPP1_niche = as.character(seu$SPP1_niche)
  )
  readr::write_tsv(plot_df, file.path(data_dir, sprintf("%s_SPP1_niche_plotdata.tsv", sample)))

  cells_by_niche <- split(colnames(seu.spp1), seu.spp1$SPP1_niche)
  niche_mean <- sapply(cells_by_niche, function(cc) {
    colMeans(niche$niche.mat.norm[cc, , drop = FALSE])
  })
  macro_order <- intersect(c("SPP1_Macro", "KRT_Macro", "VCAN_Macro",
                             "CCL18_Macro", "IL32_Macro"), rownames(niche_mean))
  row.order <- c(macro_order, setdiff(rownames(niche_mean), macro_order))
  niche_mean <- niche_mean[row.order, , drop = FALSE]
  utils::write.table(
    niche_mean,
    file = file.path(table_dir, sprintf("%s_SPP1_niche_composition.tsv", sample)),
    sep = "\t",
    quote = FALSE,
    col.names = NA
  )
  utils::write.table(
    niche_mean,
    file = file.path(data_dir, sprintf("%s_SPP1_niche_composition.tsv", sample)),
    sep = "\t",
    quote = FALSE,
    col.names = NA
  )

  # ---- 保存对象 ----
  qs::qsave(seu, file.path(niche_dir, sprintf("%s_SPP1_role_seurat.qs", sample)))
  qs::qsave(seu.spp1, file.path(niche_dir, sprintf("%s_SPP1_niche.qs", sample)))

  # ---- 三张标准图（颜色来自 sc_colors_rds 一致配色） ----
  color_book <- if (exists("sc_colors_rds", inherits = TRUE)) {
    read_sample28_colors(get("sc_colors_rds", inherits = TRUE))
  } else {
    read_sample28_colors(
      file.path(
        path.expand("~"), "projects/02_2025qsdata/20251002sample28_colors.rds"
      )
    )
  }
  role_colors <- role_colors_spp1(color_book)
  p_role <- plot_spatial_factor(
    seu,
    group_by = "SPP1_role",
    colors_named = role_colors,
    title = sprintf("%s: SPP1_Macro niche (center + neighbors)", sample),
    legend_title = "Role",
    pt.size.factor = 4.5,
    image.alpha = 0.55
  )
  save_fig(p_role, file.path(plot_dir, "SPP1_niche_highlight"), width = 7.5, height = 7)

  sub_colors <- take_n_categorical(color_book, local_niche_count)
  names(sub_colors) <- levels(seu.spp1$SPP1_niche)
  sub_plots <- lapply(names(cells_by_niche), function(nm) {
    flag_col <- paste0("is_", nm)
    seu_t <- seu
    seu_t[[flag_col]] <- factor(
      ifelse(colnames(seu) %in% cells_by_niche[[nm]], nm, "Other"),
      levels = c(nm, "Other")
    )
    plot_spatial_factor(
      seu_t,
      group_by = flag_col,
      colors_named = setNames(c(sub_colors[nm], "grey88"), c(nm, "Other")),
      title = nm,
      legend_title = "Sub-niche",
      pt.size.factor = 4.5,
      image.alpha = 0.55
    ) + ggplot2::theme(legend.position = "none")
  })
  ncol_layout <- if (length(sub_plots) <= 3) length(sub_plots) else 2
  nrow_layout <- ceiling(length(sub_plots) / ncol_layout)
  p_subs <- patchwork::wrap_plots(sub_plots, ncol = ncol_layout) +
    patchwork::plot_annotation(
      title = sprintf("%s: SPP1_Macro niche sub-clusters", sample),
      theme = ggplot2::theme(plot.title = ggplot2::element_text(
        hjust = 0.5, face = "bold", size = 16
      ))
    )
  save_fig(p_subs, file.path(plot_dir, "SPP1_sub_niche_map"),
           width = 7 * ncol_layout, height = 7 * nrow_layout)

  keep_cutoff <- 0.01
  keep_types <- row.order[apply(niche_mean, 1, max) >= keep_cutoff]
  merged_mean <- rbind(
    niche_mean[keep_types, , drop = FALSE],
    Other = colSums(niche_mean[setdiff(row.order, keep_types), , drop = FALSE])
  )
  rest <- setdiff(rownames(merged_mean), c(macro_order, "Other"))
  rest <- rest[order(-rowSums(merged_mean[rest, , drop = FALSE]))]
  row_final <- c(intersect(macro_order, rownames(merged_mean)), rest, "Other")
  merged_mean <- merged_mean[row_final, , drop = FALSE]

  data.plot <- merged_mean |>
    as.data.frame() |>
    tibble::rownames_to_column("celltype") |>
    tidyr::pivot_longer(-celltype, names_to = "niche", values_to = "fraction") |>
    dplyr::mutate(celltype = factor(celltype, levels = row_final))
  palette_ct <- palette_celltype_stack(row_final, color_book, other = "grey70")
  p_stack <- ggplot2::ggplot(data.plot, ggplot2::aes(x = niche, y = fraction, fill = celltype)) +
    ggplot2::geom_col(color = "white", linewidth = 0.15) +
    ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = c(0, 0.02)),
                                labels = scales::percent_format(accuracy = 1)) +
    ggplot2::scale_fill_manual(values = palette_ct) +
    ggplot2::labs(
      x = "SPP1 niche sub-cluster",
      y = "Fraction of cell types",
      fill = sprintf("Cell type\n(>=%.0f%%)", 100 * keep_cutoff),
      title = sprintf("%s: SPP1_Macro niche composition", sample)
    ) +
    ggplot2::theme_classic(base_size = 13) +
    ggplot2::theme(
      axis.text = ggplot2::element_text(color = "black"),
      axis.line = ggplot2::element_line(linewidth = 0.5, color = "black"),
      axis.ticks = ggplot2::element_line(linewidth = 0.5, color = "black"),
      plot.title = ggplot2::element_text(hjust = 0.5, face = "bold"),
      legend.key.size = grid::unit(0.5, "cm"),
      legend.title = ggplot2::element_text(size = 11, face = "bold"),
      legend.text = ggplot2::element_text(size = 10)
    )
  save_fig(p_stack, file.path(plot_dir, "SPP1_niche_composition"), width = 8, height = 6)

  tibble::tibble(
    sample = sample,
    filtered_spots = ncol(seu),
    SPP1_center_count = length(query.cells),
    radius_px = r_pixel,
    n_ring = n_ring,
    mean_neighbors_per_query = mean_neighbors,
    unique_neighbor_count = unique_neighbors,
    local_niche_count = local_niche_count,
    local_niche_size = paste(names(table(seu.spp1$SPP1_niche)),
                             as.integer(table(seu.spp1$SPP1_niche)),
                             sep = ":", collapse = ";"),
    fallback_used = fallback_used
  )
}
