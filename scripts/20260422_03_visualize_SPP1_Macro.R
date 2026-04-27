# -----------------------------------------------------------------------------
# 20260422_03_visualize_SPP1_Macro.R
# 空间可视化：SPP1_Macro RCTD 权重 + SPP1 基因表达 + 全部 celltype 权重
# Author: Yufei
# Date:   2026-04-22
#
# 本版改进点（精修时避免重跑分析）：
#   [数据层] 先把"可绘图对象 seu"规整好并存 qs，再把所有空间坐标 + 权重 + 基因表达
#            打包成纯数据 tibble 存 tsv，供 ggplot 原生直接画
#   [绘图层] 所有图统一 sci 主题（Function/plot_theme.R）：大 spot、viridis turbo、
#            图例右侧、png+pdf 同存。组合图用 plot_layout(guides="collect")
#            避免图例 / 标题重叠
#
# 输入：
#   output/RCTD/MRQ.Seurat.RCTD.qs          # 02 产物
#
# 输出：
#   output/plots_data/MRQ_plot_seurat.qs    # LogNormalized 之后的 Seurat
#   output/plots_data/MRQ_plot_longdata.tsv # 空间坐标 + 所有权重 + SPP1 表达（长表）
#   output/plots_data/MRQ_plot_widedata.tsv # 宽表版
#   output/plots/MRQ/*.{png,pdf}            # 图
# -----------------------------------------------------------------------------

suppressPackageStartupMessages({
  library(Seurat)
  library(qs)
  library(tidyverse)
  library(glue)
  library(patchwork)
})

source("data/paths.R")
source("Function/plot_theme.R")

sample       <- "MRQ"
in_qs        <- file.path(OBJECT_DIR, "rctd", glue("{sample}.Seurat.RCTD.qs"))
plot_dir     <- file.path(FIGURE_DIR, sample)
data_dir     <- PLOT_DATA_DIR
all_ct_dir   <- file.path(plot_dir, "all_celltype_weights")
dir.create(plot_dir,   recursive = TRUE, showWarnings = FALSE)
dir.create(all_ct_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(data_dir,   recursive = TRUE, showWarnings = FALSE)

# =============================================================================
# [数据层] 载入 + 规整，一次性存盘供精修时直接用
# =============================================================================
cat(sprintf("[read] %s\n", in_qs))
seu <- qread(in_qs)
celltypes <- seu@misc$rctd_celltypes
stopifnot(!is.null(celltypes))
cat(sprintf("[info] %d celltypes, %d spots\n", length(celltypes), ncol(seu)))

## SPP1 基因表达（LogNormalize；只在本对象做一次，之后各脚本可复用）
DefaultAssay(seu) <- "Spatial"
stopifnot("SPP1" %in% rownames(seu))
seu <- NormalizeData(seu, verbose = FALSE)

## 空间坐标 + 权重 + 基因表达 宽表
coords <- Seurat::GetTissueCoordinates(seu)[, c("x", "y")]
spp1_expr <- FetchData(seu, vars = "SPP1", layer = "data")[, "SPP1"]
wide_df <- cbind(
  spot = rownames(coords),
  coords,
  seu@meta.data[rownames(coords), celltypes, drop = FALSE],
  SPP1_expr = spp1_expr
) |> as_tibble()

long_df <- wide_df |>
  pivot_longer(cols = all_of(celltypes),
               names_to = "celltype", values_to = "weight")

qsave(seu,      file.path(data_dir, glue("{sample}_plot_seurat.qs")))
write_tsv(wide_df, file.path(data_dir, glue("{sample}_plot_widedata.tsv")))
write_tsv(long_df, file.path(data_dir, glue("{sample}_plot_longdata.tsv")))
cat(sprintf("[save] %s/{%s_plot_seurat.qs,*_widedata.tsv,*_longdata.tsv}\n",
            data_dir, sample))

# =============================================================================
# [绘图层] 连续色使用 sample28 色板高亮色；与单细胞 umap 一致
# =============================================================================

## 共同参数
PT_SIZE    <- 4.5     # spot 放大到很明显
IMG_ALPHA  <- 0.55    # H&E 背景半透明
RCTD_TRANS <- "sqrt"  # RCTD 权重多数 <0.01，sqrt 让低权重也能看出差异
color_book <- read_sample28_colors(sc_colors_rds)

## ---- 1. 全部 celltype 权重图（每张单独保存）----
cat("\n[plot] 21 个 celltype RCTD weight maps (sqrt-transformed) ...\n")
for (ct in celltypes) {
  safe <- gsub("[^A-Za-z0-9_]+", "_", ct)
  p <- plot_spatial_weight(
    seu, feature = ct,
    title = glue("RCTD weight: {ct}"),
    pt.size.factor = PT_SIZE,
    image.alpha    = IMG_ALPHA,
    scale_name     = "Weight",
    trans          = RCTD_TRANS,
    custom_ramp    = ramp_2ct(color_book, ct)
  )
  save_fig(p, file.path(all_ct_dir, glue("weight_{safe}")),
           width = 6.5, height = 6.5)
}

## ---- 2. SPP1_Macro 权重主图 ----
cat("[plot] SPP1_Macro weight ...\n")
p_spp1m <- plot_spatial_weight(
  seu, feature = "SPP1_Macro",
  title = "RCTD weight: SPP1_Macro",
  pt.size.factor = PT_SIZE,
  image.alpha    = IMG_ALPHA,
  scale_name     = "Weight",
  trans          = RCTD_TRANS,
  custom_ramp    = ramp_2ct(color_book, "SPP1_Macro")
)
save_fig(p_spp1m, file.path(plot_dir, "SPP1_Macro_weight"),
         width = 7, height = 7)

## ---- 3. SPP1 基因表达图（基因 log 值本身就是 0~2，线性 OK）----
cat("[plot] SPP1 gene expression ...\n")
p_spp1g <- plot_spatial_weight(
  seu, feature = "SPP1",
  title = "SPP1 gene expression (log-norm)",
  pt.size.factor = PT_SIZE,
  image.alpha    = IMG_ALPHA,
  scale_name     = "Log-norm",
  trans          = "identity",
  custom_ramp    = ramp_2ct(color_book, "SPP1_Macro")
)
save_fig(p_spp1g, file.path(plot_dir, "SPP1_gene_expression"),
         width = 7, height = 7)

## ---- 4. SPP1_Macro vs SPP1 gene 并列对比 ----
cat("[plot] compare panel: SPP1_Macro vs SPP1 gene ...\n")

## 两张各自独立的图，保留各自图例（色带不同）
p_spp1m_c <- p_spp1m +
  theme(legend.position   = "right",
        plot.margin       = margin(10, 10, 10, 10))
p_spp1g_c <- p_spp1g +
  theme(legend.position   = "right",
        plot.margin       = margin(10, 10, 10, 10))

p_compare <- (p_spp1m_c | p_spp1g_c) +
  plot_annotation(
    title = glue("{sample}: SPP1_Macro niche vs SPP1 gene"),
    theme = theme(plot.title = element_text(hjust = 0.5,
                                            face = "bold", size = 16))
  )
save_fig(p_compare, file.path(plot_dir, "SPP1_Macro_vs_SPP1_gene"),
         width = 15, height = 7.5)

## ---- 5. Macrophage 5 亚型 panel：六张切片统一输出 ----
macro_panel_samples <- c("QJF", "PYY", "MRQ", "ZF", "ZMX", "ZYY")
for (sample_id in macro_panel_samples) {
  cat(sprintf("[plot] %s Macro subtypes panel ...\n", sample_id))
  sample_plot_dir <- file.path(FIGURE_DIR, sample_id)
  dir.create(sample_plot_dir, recursive = TRUE, showWarnings = FALSE)

  ## MRQ 已在上方读入；其它切片只读现有 RCTD qs，不重跑 RCTD
  seu_macro <- if (sample_id == sample) {
    seu
  } else {
    qread(file.path(OBJECT_DIR, "rctd", glue("{sample_id}.Seurat.RCTD.qs")))
  }
  macro_types <- intersect(
    c("SPP1_Macro", "KRT_Macro", "VCAN_Macro", "CCL18_Macro", "IL32_Macro"),
    seu_macro@misc$rctd_celltypes
  )

  macro_plots <- lapply(macro_types, function(ct) {
    plot_spatial_weight(
      seu_macro, feature = ct,
      title = ct,
      pt.size.factor = PT_SIZE - 0.5,
      image.alpha    = IMG_ALPHA,
      scale_name     = "Weight",
      trans          = RCTD_TRANS,
      custom_ramp    = ramp_2ct(color_book, ct)
    ) +
      theme(plot.title = element_text(face = "bold"))
  })
  p_macro <- wrap_plots(macro_plots, ncol = 3) +
    plot_annotation(
      title = glue("{sample_id}: Macrophage subtypes RCTD weight"),
      theme = theme(plot.title = element_text(hjust = 0.5, face = "bold",
                                              size = 16))
    )
  save_fig(p_macro, file.path(sample_plot_dir, "Macro_subtypes_panel"),
           width = 20, height = 13)
}

cat("\n[done] 可视化完成。\n")
cat(sprintf("  Data : %s\n", normalizePath(data_dir)))
cat(sprintf("  Plots: %s\n", normalizePath(plot_dir)))
