# =============================================================================
# v1.3.1 の小規模照合 (全件実行の前に通す)
#   V1  極小データ: 旧実装 (実験側レプリカ = v1.2.x の full SVD) と solver = svd / qr / auto
#   V2  solver = "auto" の選択 (K < p で qr, fullrank = FALSE で irlba)
#   V3  aggrPCA(proj = unit / ls) と旧 fit_aggpca() (同じ proj, 同じ k)
#   V4  aggrPCA は k = K で停止する (ランク超過) → k = K - 1 を直接指定する必要
#   V5  入力 Y (未中心化 one-hot, カテゴリ名と順序, 空カテゴリ)
#   V6  代表データセット: 保存済みの旧スコア (v1.2.1 / fit_aggpca, k_rule = Km1) と照合
#       均衡, 強い逆方向不均衡, K = 20, ラベル破損を含む
# =============================================================================
# Usage: Rscript src/v131/test_v131.R <config_v131.yaml> <config_revision.yaml> <out_log> <out_tsv>
# =============================================================================
args <- commandArgs(trailingOnly = TRUE)
cfg <- yaml::read_yaml(args[1]); cfgr <- yaml::read_yaml(args[2]); out_log <- args[3]; out_tsv <- args[4]
this_dir <- dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)))
source(file.path(this_dir, "use_v131.R")); source(file.path(this_dir, "compare_helpers.R"))
source(file.path(this_dir, "..", "revision", "common.R"))
source(file.path(this_dir, "..", "revision", "methods.R"))   # 旧実装 (レプリカと fit_aggpca)
pk <- use_guidedpls_v131(cfg$rlib, cfg$guidedpls_version, cfg$guidedpls_sha)

res <- list(); rows <- list()
check <- function(id, desc, ok, detail = "") {
  res[[length(res) + 1]] <<- sprintf("%s %-4s %s%s", ifelse(ok, "PASS", "FAIL"), id, desc,
                                     ifelse(nzchar(detail), paste0("  [", detail, "]"), ""))
  cat(res[[length(res)]], "\n")
}
add <- function(case, variant, method, ref, k, cs, d_maxrel = NA_real_, load_maxabs = NA_real_)
  rows[[length(rows) + 1]] <<- cbind(data.frame(case = case, variant = variant, method = method,
    reference = ref, k = k, stringsAsFactors = FALSE), as.data.frame(cs),
    d_maxrel = d_maxrel, loading_maxabs = load_maxabs)
gp <- function(X1, X2, Y1, Y2, k, ...) guidedPLS::guidedPLS(X1, X2, Y1, Y2, k = k, sumcor = FALSE,
                                                             cortest = FALSE, ...)
load_diff <- function(a1, a2, b1, b2) {          # loading: X1 と X2 に共通の符号
  sg <- sign(colSums(a1 * b1) + colSums(a2 * b2)); sg[sg == 0] <- 1
  max(abs(sweep(b1, 2, sg, "*") - a1), abs(sweep(b2, 2, sg, "*") - a2))
}

# ---- V1/V2: 極小データ ------------------------------------------------------
set.seed(1); K <- 4; n <- 60; p1 <- 30; p2 <- 24
z1 <- sample(rep(1:K, length.out = n)); z2 <- sample(rep(1:K, c(30, 15, 10, 5)))
cen <- matrix(rnorm(K * 3, sd = 2), K)
gen <- function(z, p) cen[z, ] %*% t(qr.Q(qr(matrix(rnorm(p * 3), p)))) + rnorm(length(z) * p, sd = 0.5)
X1 <- gen(z1, p1); X2 <- gen(z2, p2); Y1 <- one_hot(z1, K); Y2 <- one_hot(z2, K); k <- K - 1
old <- fit_gpls_core(X1, X2, Y1, Y2, k, "none")
for (sv in c("svd", "qr", "auto")) {
  f <- gp(X1, X2, Y1, Y2, k, solver = sv)
  cs <- compare_scores(old$s1, old$s2, f$scoreX1, f$scoreX2)
  dr <- max(abs(f$res$d[1:k] - old$d[1:k]) / old$d[1:k])
  ld <- load_diff(old$w1, old$w2, f$loadingYX1, f$loadingYX2)
  add("tiny", "correct", paste0("gpls_", sv), "replica(full SVD)", k, cs, dr, ld)
  check("V1", sprintf("tiny: solver=%s equals the old full-SVD replica", sv),
        cs$n_exceed == 0 && cs$sign_mismatch == 0 && dr < 1e-10 && ld < 1e-10,
        sprintf("score maxabs %.2g, d maxrel %.2g, loading maxabs %.2g", max(cs$maxabs_s1, cs$maxabs_s2), dr, ld))
}
f_qr <- gp(X1, X2, Y1, Y2, k, solver = "qr"); f_auto <- gp(X1, X2, Y1, Y2, k)
check("V2", "auto (default) returns exactly the qr result when K < p1, p2",
      identical(f_qr$scoreX1, f_auto$scoreX1) && identical(f_qr$scoreX2, f_auto$scoreX2))
o1 <- capture.output(invisible(gp(X1, X2, Y1, Y2, k, verbose = TRUE)))
o2 <- capture.output(invisible(gp(X1, X2, Y1, Y2, k, fullrank = FALSE, verbose = TRUE)))
check("V2", "auto selects qr (fullrank = TRUE) and irlba (fullrank = FALSE)",
      any(grepl("auto -> qr", o1)) && any(grepl("auto -> irlba", o2)),
      paste(grep("Solver", c(o1, o2), value = TRUE), collapse = " | "))
Xw <- X1[, 1:3]                                  # K >= p1 → auto は svd
o3 <- capture.output(invisible(gp(Xw, X2, Y1, Y2, 2, verbose = TRUE)))
check("V2", "auto falls back to svd when K >= p1", any(grepl("auto -> svd", o3)))

# ---- V3/V4: aggrPCA ---------------------------------------------------------
for (pj in c("unit", "ls")) {
  o <- fit_aggpca(X1, X2, Y1, Y2, k, pj)
  f <- guidedPLS::aggrPCA(X1, X2, Y1, Y2, k = k, proj = pj)
  cs <- compare_scores(o$s1, o$s2, f$scoreX1, f$scoreX2)
  dr <- max(abs(f$d[1:k] - o$d[1:k]) / o$d[1:k])
  ld <- load_diff(o$w1[, 1:k], o$w2[, 1:k], unname(f$L1), unname(f$L2))
  add("tiny", "correct", ifelse(pj == "unit", "aggpca", "aggpca_ls"), "fit_aggpca", k, cs, dr, ld)
  check("V3", sprintf("tiny: aggrPCA(proj=%s) equals old fit_aggpca()", pj),
        cs$n_exceed == 0 && cs$sign_mismatch == 0 && dr < 1e-10 && ld < 1e-10,
        sprintf("score maxabs %.2g, d maxrel %.2g", max(cs$maxabs_s1, cs$maxabs_s2), dr))
  e <- tryCatch({ guidedPLS::aggrPCA(X1, X2, Y1, Y2, k = K, proj = pj); "" },
                error = function(e) conditionMessage(e))
  check("V4", sprintf("aggrPCA(proj=%s) stops at k = K (rank K - 1)", pj),
        grepl("exceeds the numerical rank", e), substr(e, 1, 60))
}

# ---- V5: 入力 Y --------------------------------------------------------------
f <- guidedPLS::aggrPCA(X1, X2, Y1, Y2, k = k, proj = "ls")
check("V5", "one-hot Y: all categories used, same names and order on both sides",
      all(f$categories$used) && identical(f$categories$category, colnames(Y1)) &&
        identical(colnames(Y1), colnames(Y2)) && all(Y1 %in% c(0, 1)) && all(Y2 %in% c(0, 1)))
e <- tryCatch({ guidedPLS::aggrPCA(X1, X2, scale(Y1, scale = FALSE), Y2, k = k); "" },
              error = function(e) conditionMessage(e))
check("V5", "a centred Y is rejected by aggrPCA", grepl("negative entries", e))

# ---- V6: 代表データセット (保存済みの旧スコアと照合) -------------------------
reps <- list(c("imbalance", "balanced_noise0.8_seed1"), c("imbalance", "high_diff_noise0.8_seed1"),
             c("imbalance", "high_diff_noise1.2_seed7"), c("gran_fixed", "hier_noise0.8_seed1"),
             c("gran_matched", "K20_noise1.2_seed3"), c("corruption", "base_noise0.8_seed1"),
             c("corruption", "base_noise0.2_seed12"))
for (rp in reps) {
  ex <- rp[1]; ds <- rp[2]
  sim <- readRDS(file.path("output/revision", ex, "sim", ds, "sim.rds"))
  osc <- readRDS(file.path("output/revision", ex, "fit", ds, "scores.rds"))
  k_max <- as.integer(cfgr$experiments[[ex]]$k_max)
  worst <- 0; nex <- 0; nmis <- 0; wd <- 0; wl <- 0; nv <- 0
  for (variant in names(sim$meta)) {
    mv <- sim$meta[[variant]]; Kv <- mv$K; kk <- min(k_max, Kv - 1)
    Y1 <- one_hot(mv$m1, Kv); Y2 <- one_hot(mv$m2, Kv)
    rp_old <- fit_gpls_core(sim$X1, sim$X2, Y1, Y2, kk, "none")
    for (sv in c("svd", "qr")) {
      f <- gp(sim$X1, sim$X2, Y1, Y2, kk, solver = sv)
      o <- osc[[variant]]$gpls$Km1
      cs <- compare_scores(o$s1, o$s2, f$scoreX1, f$scoreX2)
      dr <- max(abs(f$res$d[1:kk] - rp_old$d[1:kk]) / rp_old$d[1:kk])
      ld <- load_diff(rp_old$w1, rp_old$w2, f$loadingYX1, f$loadingYX2)
      add(paste(ex, ds), variant, paste0("gpls_", sv), "stored v1.2.1 scores; d and loading vs replica", kk, cs, dr, ld)
      worst <- max(worst, cs$maxabs_s1, cs$maxabs_s2); nex <- nex + cs$n_exceed
      nmis <- nmis + cs$sign_mismatch; wd <- max(wd, dr); wl <- max(wl, ld)
    }
    for (pj in c("unit", "ls")) {
      m <- ifelse(pj == "unit", "aggpca", "aggpca_ls")
      f <- guidedPLS::aggrPCA(sim$X1, sim$X2, Y1, Y2, k = kk, proj = pj)
      o <- osc[[variant]][[m]]$Km1; oo <- fit_aggpca(sim$X1, sim$X2, Y1, Y2, kk, pj)
      cs <- compare_scores(o$s1, o$s2, f$scoreX1, f$scoreX2)
      dr <- max(abs(f$d[1:kk] - oo$d[1:kk]) / oo$d[1:kk])
      ld <- load_diff(oo$w1[, 1:kk, drop = FALSE], oo$w2[, 1:kk, drop = FALSE], unname(f$L1), unname(f$L2))
      add(paste(ex, ds), variant, m, "stored fit_aggpca scores; d and loading vs refit", kk, cs, dr, ld)
      worst <- max(worst, cs$maxabs_s1, cs$maxabs_s2); nex <- nex + cs$n_exceed
      nmis <- nmis + cs$sign_mismatch; wd <- max(wd, dr); wl <- max(wl, ld)
      stopifnot(all(f$categories$used))
    }
    nv <- nv + 1
  }
  check("V6", sprintf("%s/%s (%d variants): svd, qr, aggrPCA equal the stored old scores", ex, ds, nv),
        nex == 0 && nmis == 0,
        sprintf("score maxabs %.2g, exceed %d, d maxrel %.2g, loading maxabs %.2g", worst, nex, wd, wl))
}

tab <- do.call(rbind, rows); write_tsv(tab, out_tsv)
n_fail <- sum(grepl("^FAIL", unlist(res)))
writeLines(c(sprintf("guidedPLS %s (%s) from %s", pk$version, pk$sha, pk$path),
             paste(names(runtime_info()), runtime_info(), sep = "=", collapse = "  "),
             unlist(res), sprintf("%d checks, %d failed", length(res), n_fail)), out_log)
cat(sprintf("%d checks, %d failed\n", length(res), n_fail))
if (n_fail > 0) quit(status = 1)
