# =============================================================================
# guidedPLS v1.3.1 専用ライブラリの読み込みと版の確認
#   各実行プロセスの最初に呼ぶ。版・導入場所・固定 SHA が一致しなければ停止する。
# =============================================================================
in_container <- function()
  nzchar(Sys.getenv("APPTAINER_CONTAINER")) || nzchar(Sys.getenv("SINGULARITY_CONTAINER")) ||
    file.exists("/.dockerenv")

# lib_dir の専用ライブラリから読み込む。コンテナ (ghcr.io/rikenbit/guidedpls:<sha>,
# snakemake --use-singularity) の中ではイメージに入っている guidedPLS を使う。
# イメージはソースから R CMD INSTALL されていて RemoteSha を持たないので、
# コンテナ内では版だけを確認する (SHA はイメージのタグで固定)。
use_guidedpls_v131 <- function(lib_dir, version, sha) {
  cont <- in_container()
  if (!cont) {
    if (is.null(lib_dir) || !nzchar(lib_dir) || !dir.exists(lib_dir))
      stop("v1.3.1 library not found: ", lib_dir, call. = FALSE)
    lib_dir <- normalizePath(lib_dir)
    .libPaths(c(lib_dir, .libPaths()))
  }
  if ("guidedPLS" %in% loadedNamespaces())
    stop("guidedPLS was loaded before the v1.3.1 library was selected", call. = FALSE)
  suppressPackageStartupMessages(library(guidedPLS))
  v   <- as.character(utils::packageVersion("guidedPLS"))
  loc <- normalizePath(find.package("guidedPLS"))
  got <- utils::packageDescription("guidedPLS")$RemoteSha
  if (!identical(v, version))
    stop(sprintf("guidedPLS %s is loaded, %s is required", v, version), call. = FALSE)
  if (cont) {
    got <- paste0("container:", Sys.getenv("APPTAINER_CONTAINER", Sys.getenv("SINGULARITY_CONTAINER", "docker")))
  } else {
    if (!identical(dirname(loc), lib_dir))
      stop(sprintf("guidedPLS is loaded from %s, not from %s", loc, lib_dir), call. = FALSE)
    if (!identical(got, sha))
      stop(sprintf("guidedPLS source SHA is %s, %s is required", got, sha), call. = FALSE)
  }
  cat(sprintf("guidedPLS %s  SHA %s  from %s\n", v, got, loc))
  invisible(list(version = v, path = loc, sha = got))
}

# 実行環境の 1 行記録 (R, BLAS, スレッド数, ホスト)
runtime_info <- function() {
  si <- utils::sessionInfo()
  c(R = as.character(getRversion()), BLAS = basename(si$BLAS), LAPACK = basename(si$LAPACK),
    OMP_NUM_THREADS = Sys.getenv("OMP_NUM_THREADS", NA),
    OPENBLAS_NUM_THREADS = Sys.getenv("OPENBLAS_NUM_THREADS", NA),
    host = Sys.info()[["nodename"]])
}
