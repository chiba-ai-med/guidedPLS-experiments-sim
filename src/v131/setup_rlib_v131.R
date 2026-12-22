# =============================================================================
# guidedPLS v1.3.1 専用の R ライブラリを作る
#   - conda 環境 (guidedPLS v1.2.0) と output/revision/Rlib (v1.2.1) には触れない
#   - rikenbit/guidedPLS を固定 SHA で導入 (依存パッケージは conda 環境のものを使う)
# =============================================================================
# Usage: Rscript src/v131/setup_rlib_v131.R <lib_dir> <version> <sha> <done_file>
# =============================================================================
args <- commandArgs(trailingOnly = TRUE)
lib_dir <- args[1]; version <- args[2]; sha <- args[3]; done_f <- args[4]
old_libs <- normalizePath(c(.Library, "output/revision/Rlib"), mustWork = FALSE)
dir.create(lib_dir, recursive = TRUE, showWarnings = FALSE)
lib_dir <- normalizePath(lib_dir)
if (lib_dir %in% old_libs) stop("refusing to install into an existing library: ", lib_dir)

remotes::install_github(paste0("rikenbit/guidedPLS@", sha), lib = lib_dir,
                        dependencies = FALSE, upgrade = "never", quiet = TRUE,
                        build_vignettes = FALSE)
v   <- as.character(packageVersion("guidedPLS", lib.loc = lib_dir))
got <- packageDescription("guidedPLS", lib.loc = lib_dir)$RemoteSha
stopifnot(identical(v, version), identical(got, sha))
si <- sessionInfo()
writeLines(c("item\tversion_or_value\tnote",
             sprintf("guidedPLS\t%s\t%s", v, got),
             sprintf("library\t%s\t-", lib_dir),
             sprintf("R\t%s\t-", as.character(getRversion())),
             sprintf("irlba\t%s\tconda env r-guidedpls", as.character(packageVersion("irlba"))),
             sprintf("Matrix\t%s\tconda env r-guidedpls", as.character(packageVersion("Matrix"))),
             sprintf("BLAS\t%s\t-", basename(si$BLAS)),
             sprintf("LAPACK\t%s\t-", basename(si$LAPACK)),
             sprintf("host\t%s\t-", Sys.info()[["nodename"]]),
             sprintf("installed\t%s\t-", format(Sys.time(), "%Y-%m-%d %H:%M"))), done_f)
cat(sprintf("guidedPLS %s (%s) installed in %s\n", v, got, lib_dir))
