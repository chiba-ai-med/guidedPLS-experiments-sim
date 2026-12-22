# =============================================================================
# 実験 E (計算コスト) — guidedPLS v1.3.1。1 手法・1 サイズ・1 seed を 1 プロセスで測る
#
# src/revision/bench_cost.R と同じデータ生成 (同じ seed なら同じ入力)、同じ計測:
#   time_sec       : fit だけの経過時間 (データ生成, R 起動, パッケージ読み込み,
#                    照合用スコアの保存は含まない)
#   rss_before_mb  : fit 直前のプロセスのピーク RSS (VmHWM)。bench_cost.R と同じ定義
#   rss_peak_mb    : fit 後のプロセスのピーク RSS (VmHWM)。bench_cost.R と同じ定義
#   rss_cur_before_mb : fit 直前の RSS (VmRSS)
#   r_heap_peak_mb : fit 中の R ヒープ最大使用量 (gc の max used)
#   cpu_sec        : fit の CPU 時間 (user + system)。1 スレッドなら time_sec とほぼ同じ
#
#   gpls_svd   : guidedPLS(solver = "svd")    p1 x p2 行列の full SVD (v1.2.x の既定と同じ計算)
#   gpls_qr    : guidedPLS(solver = "qr")     thin QR (v1.3.x の既定 "auto" が選ぶ)
#   gpls_irlba : guidedPLS(solver = "irlba")  切断 SVD (bench_cost.R の gpls_irlba と同じ系列)
#   aggpca     : aggrPCA(proj = "unit")
# 計測区間の外でスコアを保存し、svd と qr の一致を後で照合する。
# =============================================================================
# Usage: Rscript src/v131/bench_cost_v131.R <rlib> <version> <sha> <method> <p1> \
#   <n_per_class> <K> <noise> <rep> <out_tsv> <out_scores.rds>
# =============================================================================
args <- commandArgs(trailingOnly = TRUE)
rlib <- args[1]; version <- args[2]; sha <- args[3]; method <- args[4]; p1 <- as.integer(args[5])
n_pc <- as.integer(args[6]); K <- as.integer(args[7]); noise <- as.numeric(args[8])
rep_id <- as.integer(args[9]); out_tsv <- args[10]; out_sc <- args[11]

this_dir <- dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)))
source(file.path(this_dir, "..", "revision", "common.R")); source(file.path(this_dir, "use_v131.R"))
pk <- use_guidedpls_v131(rlib, version, sha)
load1 <- tryCatch(as.numeric(strsplit(readLines("/proc/loadavg"), " ")[[1]][1]), error = function(e) NA)

# ---- データ生成 (bench_cost.R と同一) ----------------------------------------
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
cur_rss_mb <- function() {
  v <- grep("^VmRSS:", readLines("/proc/self/status"), value = TRUE)
  as.numeric(gsub("[^0-9]", "", v)) / 1024
}

invisible(gc(reset = TRUE)); rss0 <- peak_rss_mb(); cur0 <- cur_rss_mb()
tm <- system.time({
  fit <- switch(method,
    gpls_svd   = guidedPLS::guidedPLS(X1, X2, Y1, Y2, k = k, solver = "svd", sumcor = FALSE, cortest = FALSE),
    gpls_qr    = guidedPLS::guidedPLS(X1, X2, Y1, Y2, k = k, solver = "qr", sumcor = FALSE, cortest = FALSE),
    gpls_irlba = guidedPLS::guidedPLS(X1, X2, Y1, Y2, k = k, solver = "irlba", sumcor = FALSE, cortest = FALSE),
    aggpca     = guidedPLS::aggrPCA(X1, X2, Y1, Y2, k = k, proj = "unit"),
    stop("unknown method: ", method))
})
# cpu_sec (user + system) が time_sec とほぼ等しければ、fit は 1 スレッドで動いている
cpu <- sum(tm[c("user.self", "sys.self")]); tm <- tm[["elapsed"]]
g <- gc(); rss1 <- peak_rss_mb()

ri <- runtime_info()
write_tsv(data.frame(method = method, p1 = p1, p2 = p2, n1 = n, n2 = n, K = K, k = k,
                     rep = rep_id, time_sec = tm, cpu_sec = cpu, rss_before_mb = rss0,
                     rss_peak_mb = rss1, r_heap_peak_mb = sum(g[, 6]),
                     rss_cur_before_mb = cur0, loadavg1_at_start = load1,
                     guidedPLS = pk$version, R = ri[["R"]], BLAS = ri[["BLAS"]],
                     omp_threads = ri[["OMP_NUM_THREADS"]], openblas_threads = ri[["OPENBLAS_NUM_THREADS"]],
                     host = ri[["host"]], stringsAsFactors = FALSE), out_tsv)
dir.create(dirname(out_sc), recursive = TRUE, showWarnings = FALSE)
saveRDS(list(s1 = unname(as.matrix(fit$scoreX1)), s2 = unname(as.matrix(fit$scoreX2)),
             d = if (is.null(fit$res)) fit$d else fit$res$d), out_sc)
cat(sprintf("%s p1=%d p2=%d rep=%d: %.3f s, peak RSS %.0f MB (before fit %.0f MB)\n",
            method, p1, p2, rep_id, tm, rss1, rss0))
