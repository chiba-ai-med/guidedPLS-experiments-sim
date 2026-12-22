# =============================================================================
# v1.3.1 の各実行プロセスが記録した版と実行環境を集める
#   (fit のログの先頭 2 行: use_guidedpls_v131() と runtime_info() の出力)
# =============================================================================
# Usage: Rscript src/v131/collect_environment.R <v131_root> <out_tsv>
# =============================================================================
args <- commandArgs(trailingOnly = TRUE); root <- args[1]; out <- args[2]
grab <- function(files, what) {
  x <- vapply(files, function(f) {
    l <- readLines(f, n = 12, warn = FALSE)
    paste(c(grep("^guidedPLS [0-9]", l, value = TRUE)[1], grep("^R=", l, value = TRUE)[1]), collapse = "  ")
  }, "")
  t <- as.data.frame(table(environment = x), stringsAsFactors = FALSE)
  data.frame(step = what, processes = t$Freq, environment = t$environment)
}
rev_logs <- Sys.glob(file.path(root, "revision", "*", "fit", "*", "run.log"))
f2 <- Sys.glob(file.path(root, "fig2", "analysis", "*", "*", "run_info.tsv"))
f2tab <- vapply(f2, function(f) { d <- read.delim(f, header = FALSE, fill = TRUE, col.names = paste0("V", 1:4))
  g <- d[d$V1 == "guidedPLS", ]; v <- setNames(d$V2, d$V1)
  sprintf("guidedPLS %s  SHA %s  from %s  R=%s  BLAS=%s  LAPACK=%s  OMP_NUM_THREADS=%s  OPENBLAS_NUM_THREADS=%s  host=%s",
          g$V2, g$V3, g$V4, v[["R"]], v[["BLAS"]], v[["LAPACK"]], v[["OMP_NUM_THREADS"]], v[["OPENBLAS_NUM_THREADS"]], v[["host"]]) }, "")
t2 <- as.data.frame(table(environment = f2tab), stringsAsFactors = FALSE)
tab <- rbind(grab(rev_logs, "revision fits (run_methods_v131.R, one process per data set)"),
             data.frame(step = "Figure 2 fits (run_guidedpls.R)", processes = t2$Freq, environment = t2$environment))
write.table(tab, out, sep = "\t", quote = FALSE, row.names = FALSE)
print(tab)
