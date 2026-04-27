# -----------------------------------------------------------------------------
# 20260422_00_setup_env.R
# 在 pixi 环境内安装 conda 没有的 R 包：spacexr (RCTD) 与 RcppML
# Author: Yufei
# Date:   2026-04-22
#
# 用法：
#   cd /mnt/e/workspace/SP00-SPP1-Niche-2026
#   pixi run Rscript scripts/20260422_00_setup_env.R
# -----------------------------------------------------------------------------

# -- 环境自检：确认运行在 pixi 环境，避免误装到系统 R --
libp <- .libPaths()[1]
if (!grepl(".pixi/envs/default", libp, fixed = TRUE)) {
  stop("检测到 .libPaths 不在 pixi 环境中：", libp,
       "\n请通过 `pixi run Rscript ...` 运行本脚本。")
}
cat("[info] R lib path:", libp, "\n")
cat("[info] R version :", R.version.string, "\n\n")

# -- 需要保证的 R 包清单 --
# 经验证：remotes::install_github 的 tarball 下载在本地网络非常慢，
# 改为 `git clone` 到 /tmp 后 R CMD INSTALL 更可靠
need_git <- list(
  spacexr = "https://github.com/dmcable/spacexr.git",
  RcppML  = "https://github.com/zdebruine/RcppML.git"
)

install_from_git <- function(pkg, url) {
  if (requireNamespace(pkg, quietly = TRUE)) {
    cat(sprintf("[skip] %s %s 已安装\n", pkg, packageVersion(pkg)))
    return(invisible())
  }
  src_dir <- file.path(tempdir(), pkg)
  if (dir.exists(src_dir)) unlink(src_dir, recursive = TRUE)

  cat(sprintf("[clone]   %s from %s ...\n", pkg, url))
  clone_status <- system2("git", c("clone", "--depth", "1", url, src_dir))
  if (clone_status != 0) stop(sprintf("git clone %s failed", pkg))

  cat(sprintf("[install] %s via R CMD INSTALL ...\n", pkg))
  inst_status <- system2(
    file.path(R.home("bin"), "R"),
    c("CMD", "INSTALL", src_dir, "--no-docs", "--no-help")
  )
  if (inst_status != 0) stop(sprintf("R CMD INSTALL %s failed", pkg))
}

for (pkg in names(need_git)) {
  install_from_git(pkg, need_git[[pkg]])
}

# -- 最终验证 --
cat("\n=== Final check ===\n")
for (pkg in names(need_git)) {
  ok <- requireNamespace(pkg, quietly = TRUE)
  cat(sprintf("  %-10s %s%s\n", pkg, ok,
              if (ok) paste0(" (", packageVersion(pkg), ")") else ""))
}

cat("\n[ok] setup 完成。\n")
