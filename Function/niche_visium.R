# -----------------------------------------------------------------------------
# niche_visium.R — Visium 空间邻域计算与 NMF（复用果子学 SP00-CellNiche-2025）
# Author: Yufei (adapted from Jarning/果子学)
# Date:   2026-04-22
#
# 提供三个函数：
#   estimate_visium_radius()  按 Visium 正六边形格点几何估计 n_ring 邻域半径
#   CalNichMatrix()           围绕 query 细胞，按固定半径计算邻域内各 celltype 的平均权重
#   RunNMF()                  对 niche 矩阵做 NMF，返回 W / H 矩阵
# -----------------------------------------------------------------------------


#' estimate_visium_radius: 按 Visium 六边形格点几何估算 n_ring 邻域半径
#'
#' Visium 是正六边形格点：每个内部 spot 周围有
#'   1 ring -> 6 邻居 (中心间距 = 100 μm，Visium V1/V2 规格)
#'   2 ring -> 18 邻居 (含 1 ring)
#'   3 ring -> 36 邻居 (含 1+2 ring)
#'
#' 思路（脱离 scalefactors 准确性，纯几何 + 数据驱动）：
#'   - 第 k 个最近邻距离 (kNNdist) 直接告诉我们：要覆盖前 k 个邻居，半径至少多少
#'   - 1 ring -> 取 6th NN，2 ring -> 18th NN，3 ring -> 36th NN
#'   - 用 dist_q (默认 0.50, 即中位数) 跨所有 spot 综合，避开
#'     tissue 边缘 spot（它们的 6th NN 远偏大）
#'   - 乘 tol = 1.05 容差吸收数值波动
#'
#' @param coords  data.frame 含 x,y（pixel 坐标，通常来自 GetTissueCoordinates(seu)）
#' @param n_ring  整数 1/2/3，要包含的圈层数（默认 1，即 6 邻居）
#' @param tol     容差倍数，默认 1.05
#' @param dist_q  跨 spot 的"第 k 邻居距离"分位数，默认 0.50（median，最稳健）
#'
#' @return list(target_k, kth_nn_distance, r_pixel, summary_str, ...)
estimate_visium_radius <- function(coords,
                                   n_ring = 1,
                                   tol    = 1.05,
                                   dist_q = 0.50) {
  stopifnot(n_ring %in% c(1, 2, 3),
            all(c("x", "y") %in% colnames(coords)))

  ## n_ring -> 应包入的邻居数 k（六边形格点公式）
  k_per_ring <- c(`1` = 6, `2` = 18, `3` = 36)
  target_k   <- unname(k_per_ring[as.character(n_ring)])

  ## dbscan::kNN 返回 list($dist 矩阵 N×k；不含 spot 自身）
  ## $dist[, j] 即"每个 spot 的第 j 近邻距离向量"
  knn_obj <- dbscan::kNN(coords[, c("x", "y")], k = target_k)
  dmat    <- knn_obj$dist

  ## 估第 1 邻居距离 (用于报告 spot 间距)
  spacing_1nn <- as.numeric(quantile(dmat[, 1], 0.5))

  ## 半径 = 第 target_k 邻居距离的 dist_q 分位数 × tol
  ## tissue 内部 spot 的 NN_6 ≈ 388 px（六边形）；边缘 spot NN_6 偏大
  ## 用 q50（median）能让 ≥50% 的内部 spot 完整覆盖 6 邻居
  kth_q    <- as.numeric(quantile(dmat[, target_k], dist_q))
  r_pixel  <- kth_q * tol

  summary_str <- sprintf(
    paste("n_ring=%d (k=%d neighbors target) |",
          "1st-NN median = %.1f px |",
          "%dth-NN q%d = %.1f px |",
          "tol = %.2f | r = %.1f px"),
    n_ring, target_k,
    spacing_1nn,
    target_k, round(100 * dist_q), kth_q,
    tol, r_pixel
  )
  list(
    n_ring          = n_ring,
    target_k        = unname(target_k),
    spacing_1nn_px  = spacing_1nn,
    kth_nn_distance = kth_q,
    tol             = tol,
    r_pixel         = r_pixel,
    summary_str     = summary_str
  )
}


#' CalNichMatrix: 计算以 query 细胞为中心的邻域细胞类型组成矩阵（Visium）
#'
#' @param seu         Seurat 对象，需包含 GetTissueCoordinates(x,y) 与权重列
#' @param query.cells character，待评估邻域的 spot 名（需在 seu 中）
#' @param r           numeric，邻域半径（与坐标同单位，pixel；默认 400 约 120μm）
#' @param anno_col    character，细胞类型权重矩阵的列名（如 c("Tumor","CAF",...)）
#' @param use_pbapply logical，是否显示进度条
#' @param return_neighbors logical，是否返回 frNN 邻居索引
#'
#' @return list：
#'   - niche.mat       邻域内各类型平均权重（行=query，列=celltype）
#'   - niche.mat.norm  行归一化（比例，行和=1）
#'   - type.levels     细胞类型名
#'   - neighbors       可选，返回每个 query 的邻居 cell barcodes
CalNichMatrix <- function(seu,
                          query.cells,
                          r = 400,
                          anno_col,
                          use_pbapply = TRUE,
                          return_neighbors = FALSE) {

  # ---------- 输入检查 ----------
  stopifnot(is.character(query.cells), length(query.cells) > 0)
  stopifnot(is.character(anno_col),    length(anno_col)   > 0)

  missing_cols <- setdiff(anno_col, colnames(seu@meta.data))
  if (length(missing_cols) > 0) {
    stop(sprintf("meta.data 中缺少以下列: %s",
                 paste(missing_cols, collapse = ", ")))
  }

  # ---------- 提取空间坐标 ----------
  coords    <- Seurat::GetTissueCoordinates(seu)[, c("x", "y"), drop = FALSE]
  ref.cells <- rownames(coords)
  if (is.null(ref.cells)) {
    ref.cells <- rownames(seu@meta.data)
    rownames(coords) <- ref.cells
  }

  # 仅保留对象中的 query cells
  query.cells <- intersect(query.cells, ref.cells)
  if (length(query.cells) == 0) stop("没有 query.cells 出现在 seu 中。")

  # ---------- 取权重矩阵 ----------
  weights     <- seu@meta.data[, anno_col, drop = FALSE]
  type.levels <- colnames(weights)

  # ---------- 邻域查询（固定半径 r） ----------
  Q    <- coords[query.cells, , drop = FALSE]
  nbrs <- dbscan::frNN(coords, eps = r, query = Q, sort = FALSE)

  # ---------- 逐 query 计算邻域平均权重 ----------
  apply_fun <- if (use_pbapply && requireNamespace("pbapply", quietly = TRUE)) {
    pbapply::pblapply
  } else {
    lapply
  }

  niche.list <- apply_fun(nbrs$id, function(nn) {
    if (length(nn) == 0) {
      rep(0, length(type.levels))       # 无邻居 → 全零向量
    } else {
      colMeans(weights[ref.cells[nn], , drop = FALSE])
    }
  })

  niche.mat <- do.call(rbind, niche.list)
  rownames(niche.mat) <- rownames(Q)
  colnames(niche.mat) <- type.levels

  # ---------- 行归一化（邻域内部组成比例） ----------
  row_sums <- rowSums(niche.mat)
  niche.mat.norm <- niche.mat
  nz <- row_sums > 0
  niche.mat.norm[nz, ] <- niche.mat[nz, , drop = FALSE] / row_sums[nz]

  # ---------- 返回 ----------
  out <- list(
    niche.mat      = niche.mat,
    niche.mat.norm = niche.mat.norm,
    type.levels    = type.levels
  )
  if (return_neighbors) {
    nn_barcodes <- sapply(nbrs$id, function(id) ref.cells[id])
    names(nn_barcodes) <- names(nbrs$id)
    out$neighbors <- nn_barcodes
  }
  out
}


#' RunNMF: 对 niche 矩阵做 NMF（RcppML 后端，兼容 1.x S4 返回）
#'
#' @param niche.mat 数值矩阵（行=spot，列=celltype），通常传入 niche.mat.norm
#' @param k         因子数（默认 5）
#' @param seed      随机种子
#'
#' @return list：W（行=spot，列=factor），H（行=factor，列=celltype）
RunNMF <- function(niche.mat, k = 5, seed = 1024) {
  model <- RcppML::nmf(niche.mat, k = k, verbose = FALSE, seed = seed)

  ## RcppML 1.x 返回 S4 'nmf' 对象，用 @ 访问 slot
  if (isS4(model)) {
    H <- model@h
    W <- model@w
  } else {
    ## 向后兼容老版本 list 返回
    H <- model$h
    W <- model$w
  }

  rownames(H) <- paste0("factor_", seq_len(nrow(H)))
  colnames(H) <- colnames(niche.mat)

  rownames(W) <- rownames(niche.mat)
  colnames(W) <- rownames(H)

  list(W = W, H = H)
}
