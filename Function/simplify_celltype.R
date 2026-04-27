# -----------------------------------------------------------------------------
# simplify_celltype.R — 将 detailed_celltype_simpleT 合并为 ~20 类（适配 RCTD）
# Author: Yufei
# Date:   2026-04-22
#
# 粒度原则：
#   1. Macrophage 5 个亚型完整保留（SPP1/KRT/VCAN/CCL18/IL32_Macro）+ Mono
#   2. Ep1-Ep9 合并为 Epithelial（Visium spot 分辨率下上皮细分意义不大）
#   3. CD4/CD8 细亚群合并为 CD4_T / CD8_T；Treg 保留
#   4. Fib 亚型合并为 Fibroblast；Myofibroblast 保留
#   5. DC 保留细粒度：cDC1/cDC2/pDC/LAMP3_cDC
#
# 映射由 `celltype_map` 数据框显式定义，用户可按需要修改。
# -----------------------------------------------------------------------------

celltype_map <- tibble::tribble(
  ~from,            ~to,
  # ---- 上皮（9 亚群全部并为 Epithelial） ----
  "Ep1",            "Epithelial",
  "Ep2",            "Epithelial",
  "Ep3",            "Epithelial",
  "Ep4",            "Epithelial",
  "Ep5",            "Epithelial",
  "Ep6",            "Epithelial",
  "Ep7",            "Epithelial",
  "Ep8",            "Epithelial",
  "Ep9",            "Epithelial",

  # ---- CD4 T ----
  "CD4.Tn",         "CD4_T",
  "CD4.Tm",         "CD4_T",
  "CD4.Tem",        "CD4_T",
  "CD4.Tfh",        "CD4_T",
  "CD4.Th17",       "CD4_T",
  "CD4.Treg",       "CD4_Treg",   # Treg 保留为独立类

  # ---- CD8 T ----
  "CD8.Tn",         "CD8_T",
  "CD8.Tm",         "CD8_T",
  "CD8.Tem",        "CD8_T",
  "CD8.Trm",        "CD8_T",
  "CD8.Tex",        "CD8_T",
  "CD8.Tc17",       "CD8_T",
  "CD8.Temra",      "CD8_T",
  "CD8.NK-like",    "NK",         # KIR+TXK+ 偏 NK，合并到 NK
  "NK",             "NK",

  # ---- Myeloid: Macrophage 亚型保留 ----
  "SPP1_Macro",     "SPP1_Macro",
  "KRT_Macro",      "KRT_Macro",
  "VCAN_Macro",     "VCAN_Macro",
  "CCL18_Macro",    "CCL18_Macro",
  "IL32_Macro",     "IL32_Macro",
  "Mono",           "Mono",

  # ---- DC ----
  "CD1C_cDC",       "cDC2",       # CD1C+ 为 cDC2 marker
  "CLEC9A_cDC",     "cDC1",       # CLEC9A+ 为 cDC1 marker
  "LAMP3_cDC",      "LAMP3_cDC",  # 成熟 DC，保留
  "pDC",            "pDC",

  # ---- Fibroblast 亚型并为 Fibroblast ----
  "MMP11_fib",      "Fibroblast",
  "S100A2_fib",     "Fibroblast",
  "GPC6_fib",       "Fibroblast",
  "GPX3_fib",       "Fibroblast",
  "CD74_fib",       "Fibroblast",
  "Myofibroblast",  "Myofibroblast",

  # ---- Stroma & 免疫余类 ----
  "Endothelial",    "Endothelial",
  "Lymphovascular", "Lymphovascular",   # 淋巴管内皮，独立保留
  "Mast cell",      "Mast_cell",
  "B cell",         "B_cell",
  "Plasma cell",    "Plasma_cell"
)


#' simplify_celltype: 按 celltype_map 合并粒度
#'
#' @param x character 向量，值来自 seu$detailed_celltype_simpleT
#' @param map data.frame，列 `from`/`to`，默认使用全局 `celltype_map`
#'
#' @return character 向量，长度同 x。未在 map 中出现的值会被设为 "Other"
#'         并抛出警告（便于发现遗漏的新 label）。
simplify_celltype <- function(x, map = celltype_map) {
  stopifnot(all(c("from", "to") %in% colnames(map)))

  x   <- as.character(x)
  out <- map$to[match(x, map$from)]

  missing_idx <- is.na(out)
  if (any(missing_idx)) {
    missing_labels <- unique(x[missing_idx])
    warning(sprintf(
      "simplify_celltype: 以下 %d 个 label 未在 celltype_map 中: %s；已归为 'Other'",
      length(missing_labels),
      paste(missing_labels, collapse = ", ")
    ))
    out[missing_idx] <- "Other"
  }
  out
}
