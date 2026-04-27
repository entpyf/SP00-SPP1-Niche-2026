# -----------------------------------------------------------------------------
# 20260422_04_SPP1_niche_MRQ.R
# 以 SPP1_Macro 富集 spot 为中心的 cell niche 分析
# Author: Yufei
# Date:   2026-04-22 (radius 改为 n_ring 几何方案: 2026-04-25)
#
# 改版要点（精修不用重跑分析）：
#   [分析层] 所有中间产物（ niche 矩阵 / NMF / SPP1_niche 标签 / SPP1_role 标签 ）
#            写回 seu@meta.data 或 seu@misc 并存 qs，外加 TSV 方便 Python/ggplot 直读
#   [绘图层] 统一 sci 主题：大 spot、factor 离散图使用 manual color，
#            图例带黑边 + "Other" 灰色，防止小点不显眼；组合图 guide 独立避免重叠
#
# 流程：
#   1. query = SPP1_Macro 权重 top-10% spot
#   2. 邻域半径按 Visium 六边形格点几何估算 (n_ring=1, 围绕中心 spot 一圈 6 邻居)
#      —— 与果子学参考 r=100/0.3 px 的"1 ring 100μm"语义一致，但数值按本切片
#         实测 spot 间距自动校准（避免 pixel/μm 换算硬编码导致 r 失效）
#   3. CalNichMatrix → 21 列 niche 矩阵（行归一）
#   4. RcppML::nmf(k=3) → FindNeighbors/Clusters → SPP1 niche 亚型
#   5. 可视化 + 保存绘图数据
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

sample <- "MRQ"
## 相对阈值（绝对阈值在此项目权重量级下无意义）
quantile_cut <- 0.9
abs_cut      <- NULL

## 邻域半径：基于 Visium 正六边形格点几何
##   n_ring = 1 -> 围绕中心 spot 的 6 个直接邻居（≈ 100μm，参考代码语义）
##   n_ring = 2 -> 18 邻居（≈ 173μm，更广 niche 尺度）
##   n_ring = 3 -> 36 邻居
## r 由 estimate_visium_radius() 在脚本内自动按本切片 spot 间距估出，
## 不依赖 fullres pixel/μm 换算，避免果子学固定 r=333px 在不同切片失效
n_ring        <- 1
r_pixel_fixed <- NULL    # 强制固定 px 半径时给数值（用于复现旧结果），否则 NULL 走自动
nmf_k         <- 3
res_cluster   <- 0.5

in_qs      <- file.path(OBJECT_DIR, "rctd", glue("{sample}.Seurat.RCTD.qs"))
plot_dir   <- file.path(FIGURE_DIR, sample)
niche_dir  <- file.path(OBJECT_DIR, "niche")
data_dir   <- PLOT_DATA_DIR
dir.create(plot_dir,  recursive = TRUE, showWarnings = FALSE)
dir.create(niche_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(data_dir,  recursive = TRUE, showWarnings = FALSE)

# =============================================================================
# [分析层]  niche 构建 / NMF / clustering
# =============================================================================
cat(sprintf("[read] %s\n", in_qs))
seu <- qread(in_qs) |> UpdateSeuratObject()
celltypes <- seu@misc$rctd_celltypes
stopifnot("SPP1_Macro" %in% celltypes)

## ---- 1. SPP1 中心 spot ----
w_spp1 <- seu@meta.data[["SPP1_Macro"]]
cat(sprintf("[weight] SPP1_Macro range: [%.4f, %.4f], q95=%.4f\n",
            min(w_spp1), max(w_spp1), quantile(w_spp1, 0.95)))

cut_value <- if (!is.null(abs_cut)) abs_cut else quantile(w_spp1, quantile_cut)
query.cells <- rownames(seu@meta.data)[w_spp1 >= cut_value & w_spp1 > 0]
if (length(query.cells) < 10) {
  fallback <- sort(w_spp1, decreasing = TRUE)[20]
  query.cells <- rownames(seu@meta.data)[w_spp1 >= fallback & w_spp1 > 0]
}
cat(sprintf("[query] SPP1_center spots: %d / %d (cut=%.4f)\n",
            length(query.cells), ncol(seu), cut_value))

## ---- 2. 邻域半径（Visium 六边形几何 / 1 ring = 6 直接邻居） ----
coords_all <- Seurat::GetTissueCoordinates(seu)[, c("x", "y")]
if (!is.null(r_pixel_fixed)) {
  r_pixel <- r_pixel_fixed
  cat(sprintf("[radius] fixed = %.1f px\n", r_pixel))
} else {
  rad <- estimate_visium_radius(coords_all, n_ring = n_ring)
  r_pixel <- rad$r_pixel
  cat(sprintf("[radius] %s\n", rad$summary_str))
}

niche <- CalNichMatrix(
  seu,
  query.cells      = query.cells,
  r                = r_pixel,
  anno_col         = celltypes,
  return_neighbors = TRUE
)
cat(sprintf("[niche] mean neighbors per query: %.1f; unique neighbors: %d\n",
            mean(sapply(niche$neighbors, length)),
            length(setdiff(unique(unlist(niche$neighbors)), query.cells))))

## ---- 3. NMF ----
cat(sprintf("[nmf] RcppML k = %d\n", nmf_k))
nmf <- RunNMF(niche$niche.mat.norm, k = nmf_k)

## ---- 4. 对 SPP1 中心 spot 再聚类（niche 亚型）----
seu.spp1 <- subset(seu, cells = query.cells)
seu.spp1[["nmf"]] <- CreateDimReducObject(
  embeddings = nmf$W, key = "factor_", assay = DefaultAssay(seu.spp1)
)
seu.spp1 <- FindNeighbors(seu.spp1, reduction = "nmf", dims = seq_len(nmf_k),
                          verbose = FALSE, k.param = 10)
seu.spp1 <- FindClusters(seu.spp1, resolution = res_cluster,
                         cluster.name = "SPP1_niche", verbose = FALSE)
seu.spp1$SPP1_niche <- factor(paste0("SPP1_N", seu.spp1$SPP1_niche))
cat(sprintf("[cluster] %d niche sub-types: ",
            length(levels(seu.spp1$SPP1_niche))))
print(table(seu.spp1$SPP1_niche))

## ---- 5. 把 role / niche 标签写回主 seu@meta.data（方便后续作图）----
all_nbr  <- unique(unlist(niche$neighbors))
all_nbr  <- setdiff(all_nbr, query.cells)
role_vec <- rep("Other", ncol(seu))
names(role_vec) <- colnames(seu)
role_vec[all_nbr]     <- "Neighbor"
role_vec[query.cells] <- "SPP1_center"
seu$SPP1_role <- factor(role_vec,
                        levels = c("SPP1_center", "Neighbor", "Other"))
cat(sprintf("[role] SPP1_center=%d, Neighbor=%d, Other=%d\n",
            sum(seu$SPP1_role == "SPP1_center"),
            sum(seu$SPP1_role == "Neighbor"),
            sum(seu$SPP1_role == "Other")))

## 把 niche 亚型标签也合并回主对象（没进 SPP1 的 spot 标为 NA）
seu$SPP1_niche <- NA_character_
seu@meta.data[rownames(seu.spp1@meta.data), "SPP1_niche"] <-
  as.character(seu.spp1$SPP1_niche)
seu$SPP1_niche <- factor(seu$SPP1_niche,
                         levels = c(levels(seu.spp1$SPP1_niche), NA_character_),
                         exclude = NULL)

## 主对象 misc 也保存 niche 结果
seu@misc$niche_matrix      <- niche$niche.mat
seu@misc$niche_matrix_norm <- niche$niche.mat.norm
seu@misc$nmf_H             <- nmf$H
seu@misc$nmf_W             <- nmf$W
seu@misc$neighbors         <- niche$neighbors
seu@misc$query_cells       <- query.cells

# =============================================================================
# [绘图数据]  长表 / 宽表 / niche 组成 TSV
# =============================================================================
cat("\n[save] 绘图用数据 ...\n")
coords <- Seurat::GetTissueCoordinates(seu)[, c("x", "y")]
plot_df <- tibble::tibble(
  spot        = rownames(coords),
  x           = coords$x,
  y           = coords$y,
  SPP1_Macro  = w_spp1,
  SPP1_role   = as.character(seu$SPP1_role),
  SPP1_niche  = as.character(seu$SPP1_niche)
)
write_tsv(plot_df, file.path(data_dir, glue("{sample}_SPP1_niche_plotdata.tsv")))

## niche 平均组成（行顺序 Macro 亚型在前）
cells_by_niche <- split(colnames(seu.spp1), seu.spp1$SPP1_niche)
niche_mean <- sapply(cells_by_niche, function(cc) {
  colMeans(niche$niche.mat.norm[cc, , drop = FALSE])
})
macro_order <- intersect(c("SPP1_Macro","KRT_Macro","VCAN_Macro",
                            "CCL18_Macro","IL32_Macro"), rownames(niche_mean))
row.order   <- c(macro_order, setdiff(rownames(niche_mean), macro_order))
niche_mean  <- niche_mean[row.order, , drop = FALSE]

write.table(niche_mean,
            file = file.path(niche_dir, glue("{sample}_SPP1_niche_composition.tsv")),
            sep = "\t", quote = FALSE, col.names = NA)
write.table(niche_mean,
            file = file.path(data_dir, glue("{sample}_SPP1_niche_composition.tsv")),
            sep = "\t", quote = FALSE, col.names = NA)

## 保存带标签的主 seu + niche 子对象
qsave(seu,      file.path(niche_dir, glue("{sample}_SPP1_role_seurat.qs")))
qsave(seu.spp1, file.path(niche_dir, glue("{sample}_SPP1_niche.qs")))

# =============================================================================
# [绘图层]  统一 sci 主题，数据精修时可直接读上面的 qs/tsv 重画
# =============================================================================

## ---- 图 1. SPP1 中心 + 邻居高亮（sample28 色板） ----
cat("\n[plot] SPP1 role highlight ...\n")

color_book <- read_sample28_colors(sc_colors_rds)
role_colors <- role_colors_spp1(color_book)
p_role <- plot_spatial_factor(
  seu,
  group_by      = "SPP1_role",
  colors_named  = role_colors,
  title         = glue("{sample}: SPP1_Macro niche (center + neighbors)"),
  legend_title  = "Role",
  pt.size.factor = 4.5,
  image.alpha    = 0.55
)
save_fig(p_role, file.path(plot_dir, "SPP1_niche_highlight"),
         width = 7.5, height = 7)

## ---- 图 2. SPP1 niche 亚型空间分布（3 张并列）----
cat("[plot] SPP1 sub-niche map ...\n")

sub_colors <- take_n_categorical(color_book, length(cells_by_niche))
names(sub_colors) <- levels(seu.spp1$SPP1_niche)

sub_plots <- lapply(names(cells_by_niche), function(nm) {
  flag_col <- paste0("is_", nm)
  seu_t    <- seu
  seu_t[[flag_col]] <- factor(
    ifelse(colnames(seu) %in% cells_by_niche[[nm]], nm, "Other"),
    levels = c(nm, "Other")
  )
  plot_spatial_factor(
    seu_t,
    group_by     = flag_col,
    colors_named = setNames(c(sub_colors[nm], "grey88"), c(nm, "Other")),
    title        = nm,
    legend_title = "Sub-niche",
    pt.size.factor = 4.5,
    image.alpha    = 0.55
  ) + theme(legend.position = "none")
})
## 4 张图每张需要足够大才能看清 spot；ncol=2 (2x2 布局) 比横排 4 张更舒服
n_sub <- length(sub_plots)
ncol_layout <- if (n_sub <= 3) n_sub else 2
nrow_layout <- ceiling(n_sub / ncol_layout)

p_subs <- wrap_plots(sub_plots, ncol = ncol_layout) +
  plot_annotation(
    title = glue("{sample}: SPP1_Macro niche sub-clusters"),
    theme = theme(plot.title = element_text(hjust = 0.5,
                                            face  = "bold", size = 16))
  )
save_fig(p_subs, file.path(plot_dir, "SPP1_sub_niche_map"),
         width = 7 * ncol_layout, height = 7 * nrow_layout)

## ---- 图 3. Niche 组成堆积柱状图 ----
cat("[plot] SPP1 sub-niche composition barplot ...\n")

## 任一 niche 中平均占比 < 1% 的 celltype 合并成 "Other" 以简化图例
keep_cutoff  <- 0.01
keep_types   <- row.order[apply(niche_mean, 1, max) >= keep_cutoff]
merged_mean  <- rbind(
  niche_mean[keep_types, , drop = FALSE],
  Other = colSums(niche_mean[setdiff(row.order, keep_types), , drop = FALSE])
)
## 行顺序：Macro 亚型在前，其它按总量，Other 最后
rest    <- setdiff(rownames(merged_mean), c(macro_order, "Other"))
rest    <- rest[order(-rowSums(merged_mean[rest, , drop = FALSE]))]
row_final <- c(intersect(macro_order, rownames(merged_mean)), rest, "Other")
merged_mean <- merged_mean[row_final, , drop = FALSE]

data.plot <- merged_mean |>
  as.data.frame() |>
  tibble::rownames_to_column("celltype") |>
  tidyr::pivot_longer(-celltype, names_to = "niche", values_to = "fraction") |>
  dplyr::mutate(celltype = factor(celltype, levels = row_final))

## 统一调色板：sample28 有名字用原名，余下按 uvals 配
palette_ct <- palette_celltype_stack(row_final, color_book, other = "grey70")

p_stack <- ggplot(data.plot,
                  aes(x = niche, y = fraction, fill = celltype)) +
  geom_col(color = "white", linewidth = 0.15) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.02)),
                     labels = scales::percent_format(accuracy = 1)) +
  scale_fill_manual(values = palette_ct) +
  labs(
    x     = "SPP1 niche sub-cluster",
    y     = "Fraction of cell types",
    fill  = sprintf("Cell type\n(>=%.0f%%)", 100 * keep_cutoff),
    title = glue("{sample}: SPP1_Macro niche composition")
  ) +
  theme_classic(base_size = 13) +
  theme(
    axis.text.x       = element_text(angle = 0, color = "black"),
    axis.text.y       = element_text(color = "black"),
    axis.line         = element_line(linewidth = 0.5, color = "black"),
    axis.ticks        = element_line(linewidth = 0.5, color = "black"),
    plot.title        = element_text(hjust = 0.5, face = "bold"),
    legend.key.size   = unit(0.5, "cm"),
    legend.title      = element_text(size = 11, face = "bold"),
    legend.text       = element_text(size = 10)
  )
save_fig(p_stack, file.path(plot_dir, "SPP1_niche_composition"),
         width = 8, height = 6)

cat("\n[done] SPP1 niche 分析 + 可视化完成。\n")
cat(sprintf("  Data : %s\n", normalizePath(niche_dir)))
cat(sprintf("  Plots: %s\n", normalizePath(plot_dir)))
