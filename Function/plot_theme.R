# -----------------------------------------------------------------------------
# plot_theme.R — 统一 sci 风格绘图主题 & 保存函数
# Author: Yufei
# Date:   2026-04-22
# -----------------------------------------------------------------------------
## 设计要点：
##   - 连续变量用 viridis / 红-黄-蓝渐变（高对比，色盲友好）
##   - Spatial 图 pt.size.factor 默认加大到 3，image.alpha 0.5 ~ 0.6
##   - 图例字号增大，text 不折行；图例单独放在图的底部避免遮挡图
##   - 所有 ggsave 都指定 bg='white'，png 和 pdf 同时输出

suppressPackageStartupMessages({
  library(ggplot2)
  library(patchwork)
})

## 读取 sample28 色板：优先按名字匹配 celltype；未命中时按色板顺序补色
read_sample28_colors <- function(path = get0("sc_colors_rds", ifnotfound = NULL)) {
  if (is.null(path) || !file.exists(path)) {
    return(list(by_name = character(0), uvals = character(0)))
  }
  x <- readRDS(path)
  cols <- collect_named_colors(x)
  if (!length(cols)) {
    return(list(by_name = character(0), uvals = character(0)))
  }
  vals <- unname(as.character(cols))
  list(by_name = cols, uvals = vals[!duplicated(vals)])
}

collect_named_colors <- function(x) {
  if (is.character(x) && length(x) && !is.null(names(x))) {
    return(x[nzchar(names(x))])
  }
  if (is.data.frame(x)) {
    nms <- tolower(colnames(x))
    color_col <- match(TRUE, nms %in% c("color", "colour", "col", "hex", "value"))
    name_col <- match(TRUE, nms %in% c("celltype", "cell_type", "cluster", "group", "name", "ident", "annotation"))
    if (!is.na(color_col) && !is.na(name_col)) {
      out <- as.character(x[[color_col]])
      names(out) <- as.character(x[[name_col]])
      return(out[!is.na(out) & nzchar(out) & !is.na(names(out)) & nzchar(names(out))])
    }
  }
  if (is.list(x)) {
    out <- unlist(lapply(x, collect_named_colors), recursive = FALSE)
    if (length(out)) return(unlist(out))
  }
  character(0)
}

## H&E 底图上使用的固定高亮色：避开粉/红/紫/白，跨切片保持一致
spatial_safe_palette <- c(
  "#0072B2", # blue
  "#009E73", # green
  "#00A5CF", # cyan-blue
  "#E69F00", # orange
  "#F0E442", # yellow
  "#000000", # black
  "#4E9F3D", # leaf green
  "#1B9E77", # teal
  "#66A61E", # olive green
  "#A6761D", # ochre
  "#3288BD", # steel blue
  "#5AB4AC"  # blue green
)

## 用名称确定颜色，确保同一 label/feature 在不同切片中颜色一致
spatial_safe_color <- function(name = NULL, n = 1) {
  pal <- spatial_safe_palette
  if (is.null(name)) {
    return(pal[((seq_len(n) - 1L) %% length(pal)) + 1L])
  }
  key <- paste0(as.character(name), collapse = "")
  idx <- (sum(utf8ToInt(key)) %% length(pal)) + 1L
  pal[idx]
}

sample28_pick <- function(color_book, name = NULL, n = 1) {
  by_name <- color_book$by_name %||% character(0)
  if (!is.null(name) && name %in% names(by_name)) {
    return(as.character(by_name[name]))
  }
  u <- color_book$uvals %||% character(0)
  if (length(u) >= n) return(u[seq_len(n)])
  grDevices::hcl(h = seq(15, 320, length.out = max(n, 2)), c = 70, l = 58)[seq_len(n)]
}

ramp_2ct <- function(color_book, high_key, c_low = "grey88") {
  c(c_low, spatial_safe_color(high_key, 1))
}

role_colors_spp1 <- function(color_book) {
  cols <- spatial_safe_palette[1:2]
  c(SPP1_center = cols[1], Neighbor = cols[2], Other = "grey90")
}

take_n_categorical <- function(color_book, n) {
  spatial_safe_color(n = n)
}

palette_celltype_stack <- function(categories, color_book, other = "grey70") {
  cols <- sample28_pick(color_book, n = length(categories))
  out <- setNames(cols, categories)
  by_name <- color_book$by_name %||% character(0)
  matched <- intersect(categories, names(by_name))
  out[matched] <- by_name[matched]
  out["Other"] <- other
  out
}

colors_for_group_labels <- function(lvl, color_book) {
  setNames(spatial_safe_color(n = length(lvl)), lvl)
}

## sci 风格的 Spatial 权重图
##   - pt.size.factor 大（4.5+）
##   - 色带：viridis turbo，支持 sqrt 变换让低权重也能看出梯度
##   - suppress Seurat 的 "Scale for fill is already present" 警告
##
## trans: ggplot2 的变换名；权重稀疏分布用 "sqrt"，普通用 "identity"
## custom_ramp: 2–3 个 HEX 色（自 sample28 配色），有则不再用 viridis
plot_spatial_weight <- function(seu, feature,
                                title           = feature,
                                pt.size.factor  = 4.5,
                                image.alpha     = 0.55,
                                scale_name      = NULL,
                                trans           = "identity",
                                viridis_option  = "turbo",
                                limits          = NULL,
                                custom_ramp     = NULL) {
  ## SpatialFeaturePlot 内部已经加了一个 scale_fill
  p <- Seurat::SpatialFeaturePlot(
    seu,
    features       = feature,
    image.scale    = "hires",
    pt.size.factor = pt.size.factor,
    image.alpha    = image.alpha,
    stroke         = 0
  )
  ramp256 <- if (!is.null(custom_ramp) && length(custom_ramp) >= 2L) {
    grDevices::colorRampPalette(custom_ramp[seq_len(min(7L, length(custom_ramp)))], space = "Lab")(256L)
  } else {
    NULL
  }
  p <- suppressMessages({
    if (is.null(ramp256)) {
      p + ggplot2::scale_fill_viridis_c(
        option   = viridis_option,
        trans    = trans,
        limits   = limits,
        name     = scale_name %||% feature,
        na.value = "grey80",
        guide    = guide_colorbar(
          title.position = "top",
          barwidth  = unit(0.45, "cm"),
          barheight = unit(3.0,  "cm"),
          ticks.colour = "black",
          frame.colour = "black"
        )
      )
    } else {
      p + ggplot2::scale_fill_gradientn(
        colours  = ramp256,
        trans    = trans,
        limits   = limits,
        oob      = scales::squish,
        name     = scale_name %||% feature,
        na.value = "grey80",
        guide    = guide_colorbar(
          title.position = "top",
          barwidth  = unit(0.45,  "cm"),
          barheight = unit(3.0,  "cm"),
          ticks.colour = "black",
          frame.colour = "black"
        )
      )
    }
  })
  p +
    ggtitle(title) +
    labs(x = "Spatial X (pixel)", y = "Spatial Y (pixel)") +
    theme(
      plot.title       = element_text(hjust = 0.5, face = "bold", size = 14),
      legend.position  = "right",
      legend.title     = element_text(size = 11, face = "bold"),
      legend.text      = element_text(size = 10),
      axis.title       = element_text(size = 10, color = "black"),
      axis.text        = element_text(size  = 8,  color = "black")
    )
}

## sci 风格的 Spatial 离散（factor）图：用 meta.data 里的分组列上色
##   - 把 Seurat 的 `SpatialDimPlot(group.by=col)` 包一层，换 manual color，
##     让"Other"层级固定灰色不抢眼
##
## colors_named: 命名向量，名字是 factor levels，值是 HEX 颜色
plot_spatial_factor <- function(seu, group_by,
                                colors_named,
                                title          = group_by,
                                pt.size.factor = 4.5,
                                image.alpha    = 0.55,
                                legend_title   = group_by) {
  present_levels <- intersect(
    names(colors_named),
    unique(as.character(seu@meta.data[[group_by]]))
  )
  p <- suppressMessages({
    Seurat::SpatialDimPlot(
      seu,
      group.by       = group_by,
      image.scale    = "hires",
      pt.size.factor = pt.size.factor,
      image.alpha    = image.alpha,
      stroke         = 0
    ) +
      ggplot2::scale_fill_manual(
        values = colors_named,
        name   = legend_title,
        limits = present_levels,
        breaks = present_levels,
        drop   = FALSE
      )
  })
  p +
    ggtitle(title) +
    labs(x = "Spatial X (pixel)", y = "Spatial Y (pixel)") +
    guides(fill = guide_legend(
      override.aes = list(size = 4, shape = 21, color = "black")
    )) +
    theme(
      plot.title      = element_text(hjust = 0.5, face = "bold", size = 14),
      legend.position = "right",
      legend.title    = element_text(size = 11, face = "bold"),
      legend.text     = element_text(size = 10),
      legend.key      = element_rect(fill = "white", color = NA),
      axis.title      = element_text(size = 10, color = "black"),
      axis.text       = element_text(size  = 8,  color = "black")
    )
}

## 保存 png + pdf，统一 dpi 600 / 白底
save_fig <- function(p, path_prefix, width = 6, height = 6) {
  ggsave(paste0(path_prefix, ".png"), p,
         width = width, height = height,
         units = "in", dpi = 600, bg = "white")
  ggsave(paste0(path_prefix, ".pdf"), p,
         width = width, height = height,
         units = "in", device = cairo_pdf, bg = "white")
}

## 便捷的 null-coalesce 运算符
`%||%` <- function(a, b) if (is.null(a)) b else a
