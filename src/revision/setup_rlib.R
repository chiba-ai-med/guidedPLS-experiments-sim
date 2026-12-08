# =============================================================================
# Revision 用の private R library を作成する
#   - conda env (r-guidedpls, guidedPLS v1.2.0) は変更しない
#   - guidedPLS v1.2.1 (sumcor=TRUE が動作する版) と iTensor を固定 SHA で導入
# =============================================================================
# Usage: Rscript src/revision/setup_rlib.R <lib_dir> <guidedPLS_sha> <iTensor_sha> <done_file>
# =============================================================================
args    <- commandArgs(trailingOnly = TRUE)
lib_dir <- args[1]; sha_gpls <- args[2]; sha_itensor <- args[3]; done_f <- args[4]

dir.create(lib_dir, recursive = TRUE, showWarnings = FALSE)
lib_dir <- normalizePath(lib_dir)
.libPaths(c(lib_dir, .libPaths()))
options(repos = c(CRAN = "https://cloud.r-project.org"))

# iTensor の依存 einsum (Rcpp)。conda toolchain (gcc 15 + 古い sysroot) では
# 'timespec_get' エラーでコンパイルに失敗することがあるため、その場合は
# system compiler (/usr/bin/g++) を一時 Makevars 経由で使って再試行する。
if (!requireNamespace("einsum", quietly = TRUE)) {
  install.packages("einsum", lib = lib_dir, quiet = TRUE)
  if (!requireNamespace("einsum", quietly = TRUE) && file.exists("/usr/bin/g++")) {
    mk <- tempfile("Makevars")
    writeLines(c("CXX=/usr/bin/g++", "CXX11=/usr/bin/g++", "CXX14=/usr/bin/g++",
                 "CXX17=/usr/bin/g++", "CC=/usr/bin/gcc"), mk)
    Sys.setenv(R_MAKEVARS_USER = mk)
    install.packages("einsum", lib = lib_dir, quiet = TRUE)
    Sys.unsetenv("R_MAKEVARS_USER")
  }
}
remotes::install_github(paste0("rikenbit/iTensor@", sha_itensor), lib = lib_dir,
                        dependencies = FALSE, upgrade = "never", quiet = TRUE)
remotes::install_github(paste0("rikenbit/guidedPLS@", sha_gpls), lib = lib_dir,
                        dependencies = FALSE, upgrade = "never", quiet = TRUE)

v1 <- as.character(packageVersion("guidedPLS", lib.loc = lib_dir))
v2 <- as.character(packageVersion("iTensor",   lib.loc = lib_dir))
writeLines(c(sprintf("guidedPLS\t%s\t%s", v1, sha_gpls),
             sprintf("iTensor\t%s\t%s",   v2, sha_itensor),
             sprintf("R\t%s\t-", as.character(getRversion()))), done_f)
cat(sprintf("guidedPLS %s / iTensor %s installed in %s\n", v1, v2, lib_dir))
