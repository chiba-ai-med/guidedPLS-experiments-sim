# =============================================================================
# 計算コスト測定 (1 手法 1 プロセス)
#   - time_sec        : fit のみの経過時間 (データ生成・R 起動は含まない)
#   - rss_before_mb   : fit 直前のプロセス ピーク RSS (データ保持分)
#   - rss_peak_mb     : fit 後のプロセス ピーク RSS (VmHWM)
#   - r_heap_peak_mb  : fit 中の R ヒープ最大使用量 (gc の max used)
# gpls_irlba は guidedPLS(fullrank = FALSE) (切断 SVD) を指す。
# =============================================================================
# Usage: Rscript src/revision/bench_cost.R \
#   <rlib> <method> <p1> <n_per_class> <K> <noise> <rep> <out_tsv>
# =============================================================================

args <- commandArgs(trailingOnly = TRUE)
rlib <- args[1]; method <- args[2]; p1 <- as.integer(args[3])
n_pc <- as.integer(args[4]); K <- as.integer(args[5]); noise <- as.numeric(args[6])
rep_id <- as.integer(args[7]); out_tsv <- args[8]

this_dir <- dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)))
source(file.path(this_dir, "common.R")); source(file.path(this_dir, "methods.R"))
use_revision_lib(rlib)
suppressPackageStartupMessages(library(guidedPLS))

p2 <- as.integer(round(0.8 * p1)); r <- 5L; n <- n_pc * K
set.seed(rep_id)
cen <- matrix(rnorm(K * r, sd = 2), K, r)
z1 <- sample(rep(seq_len(K), each = n_pc)); z2 <- sample(rep(seq_len(K), each = n_pc))
gen <- function(z, p) {
  W <- qr.Q(qr(matrix(rnorm(p * r), p, r)))
  (cen[z, ] + rnorm(length(z) * r, sd = 0.3)) %*% t(W) + rnorm(length(z) * p, sd = noise)
}
X1 <- gen(z1, p1); X2 <- gen(z2, p2)
Y1 <- one_hot(z1, K); Y2 <- one_hot(z2, K)
k <- K - 1L

invisible(gc(reset = TRUE)); rss0 <- peak_rss_mb()
tm <- system.time({
  fit <- if (method == "gpls_irlba") {
    guidedPLS::guidedPLS(X1, X2, Y1, Y2, k = k, fullrank = FALSE)
  } else fit_method(method, X1, X2, Y1, Y2, k, 1e-6)
})[["elapsed"]]
g <- gc(); rss1 <- peak_rss_mb()

write_tsv(data.frame(method = method, p1 = p1, p2 = p2, n1 = n, n2 = n, K = K, k = k,
                     rep = rep_id, time_sec = tm, rss_before_mb = rss0,
                     rss_peak_mb = rss1, r_heap_peak_mb = sum(g[, 6])), out_tsv)
cat(sprintf("%s p1=%d p2=%d: %.2f s, peak RSS %.0f MB\n", method, p1, p2, tm, rss1))
