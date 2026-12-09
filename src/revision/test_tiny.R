# =============================================================================
# 極小データでの動作確認 (本実験の前に必ず通す)
#
#   T1  レプリカ (norm = none) がパッケージ guidedPLS と一致 (positive control)
#   T2  パッケージに列正規化した Y を渡しても結果が変わらない (行標準化で相殺)
#   T3  均衡データでは none / sqrt / mean が一致、不均衡データでは異なる
#   T4  mean 正規化の M が「クラス平均から手計算した M」と一致
#   T5  cross-association 行列のランク ≤ K − 1
#   T6  aggPCA: 次元、LS 射影でのカテゴリ重心の一致、単位ノルム loading
#   T7  gCCA (パッケージ): ±固有値対による成分の重複
#   T8  gcca_pos がパッケージの独立な方向を再現
#   T9  評価指標 (ARI / NMI / kNN / macro-F1 / per-class)
#   T10 paired PLS レプリカが既存出力と一致 (既存出力が残っている場合)
# =============================================================================
# Usage: Rscript src/revision/test_tiny.R <rlib_dir> <out_log>
# =============================================================================

args <- commandArgs(trailingOnly = TRUE)
rlib <- args[1]; out_log <- args[2]
this_dir <- dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)))
source(file.path(this_dir, "common.R")); source(file.path(this_dir, "methods.R"))
use_revision_lib(rlib)
suppressPackageStartupMessages({ library(guidedPLS); library(RANN) })

log_lines <- character(0)
say <- function(...) { s <- sprintf(...); cat(s, "\n"); log_lines <<- c(log_lines, s) }
check <- function(name, cond, detail = "") {
  say("[%s] %s %s", ifelse(cond, "PASS", "FAIL"), name, detail)
  if (!cond) { writeLines(log_lines, out_log); stop("tiny test failed: ", name) }
}
say("guidedPLS %s / R %s", packageVersion("guidedPLS"), getRversion())

# ---- 極小データ: K = 3, r = 2, p1 = 12, p2 = 10 -----------------------------
make_tiny <- function(n1_k, n2_k, seed = 1, noise = 0.3, p1 = 12, p2 = 10, r = 2) {
  set.seed(seed); K <- length(n1_k)
  cen <- matrix(rnorm(K * r, sd = 2), K, r)
  z1 <- rep(seq_len(K), n1_k); z2 <- rep(seq_len(K), n2_k)
  W1 <- qr.Q(qr(matrix(rnorm(p1 * r), p1))); W2 <- qr.Q(qr(matrix(rnorm(p2 * r), p2)))
  H1 <- cen[z1, ] + rnorm(length(z1) * r, sd = 0.3)
  H2 <- cen[z2, ] + rnorm(length(z2) * r, sd = 0.3)
  list(X1 = H1 %*% t(W1) + rnorm(length(z1) * p1, sd = noise),
       X2 = H2 %*% t(W2) + rnorm(length(z2) * p2, sd = noise),
       z1 = z1, z2 = z2, Y1 = one_hot(z1, K), Y2 = one_hot(z2, K), K = K)
}
absdiff <- function(a, b) max(abs(abs(a) - abs(b)))
bal <- make_tiny(c(10, 10, 10), c(10, 10, 10))
imb <- make_tiny(c(20, 7, 3), c(4, 8, 18))
say("tiny dims: X1 %dx%d, X2 %dx%d, Y1 %dx%d", nrow(bal$X1), ncol(bal$X1),
    nrow(bal$X2), ncol(bal$X2), nrow(bal$Y1), ncol(bal$Y1))

# ---- T1 ---------------------------------------------------------------------
for (d in list(bal = bal, imb = imb)) {
  pk <- fit_gpls(d$X1, d$X2, d$Y1, d$Y2, 2)
  rp <- fit_gpls_core(d$X1, d$X2, d$Y1, d$Y2, 2, "none")
  int <- guidedPLS:::.initguidedPLS(d$X1, d$X2, d$Y1, d$Y2, FALSE)
  cm <- gpls_cross_matrix(d$X1, d$X2, d$Y1, d$Y2, "none")
  check("T1 replica(none) == package (scores)", absdiff(pk$s1, rp$s1) < 1e-8 &&
          absdiff(pk$s2, rp$s2) < 1e-8, sprintf("maxdiff=%.2e", absdiff(pk$s1, rp$s1)))
  check("T1 replica(none) == package (matrix M)", max(abs(int$M - cm$M)) < 1e-8,
        sprintf("max|M_pkg - M_replica|=%.2e", max(abs(int$M - cm$M))))
}

# ---- T2 ---------------------------------------------------------------------
pk  <- fit_gpls(imb$X1, imb$X2, imb$Y1, imb$Y2, 2)
pkn <- fit_gpls(imb$X1, imb$X2, sweep(imb$Y1, 2, colSums(imb$Y1), "/"),
                sweep(imb$Y2, 2, colSums(imb$Y2), "/"), 2)
check("T2 package ignores column-normalised Y", absdiff(pk$s1, pkn$s1) < 1e-8,
      sprintf("maxdiff=%.2e (imbalanced data)", absdiff(pk$s1, pkn$s1)))

# ---- T3 ---------------------------------------------------------------------
f <- lapply(c("none", "sqrt", "mean"), function(nm)
  fit_gpls_core(bal$X1, bal$X2, bal$Y1, bal$Y2, 2, nm))
check("T3 balanced: none == sqrt == mean",
      absdiff(f[[1]]$s1, f[[2]]$s1) < 1e-8 && absdiff(f[[1]]$s1, f[[3]]$s1) < 1e-8)
g <- lapply(c("none", "sqrt", "mean"), function(nm)
  fit_gpls_core(imb$X1, imb$X2, imb$Y1, imb$Y2, 2, nm))
check("T3 imbalanced: none != sqrt != mean",
      absdiff(g[[1]]$s1, g[[2]]$s1) > 1e-3 && absdiff(g[[2]]$s1, g[[3]]$s1) > 1e-3,
      sprintf("none-vs-sqrt=%.3f sqrt-vs-mean=%.3f",
              absdiff(g[[1]]$s1, g[[2]]$s1), absdiff(g[[2]]$s1, g[[3]]$s1)))

# ---- T4 ---------------------------------------------------------------------
rs  <- function(X) t(scale(t(X)))
cmn <- function(X, z) scale(apply(rs(X), 2, function(col) tapply(col, z, mean)))
M_hand <- crossprod(cmn(imb$X1, imb$z1), cmn(imb$X2, imb$z2))
M_mean <- gpls_cross_matrix(imb$X1, imb$X2, imb$Y1, imb$Y2, "mean")$M
check("T4 mean-normalised M == class-mean M", max(abs(M_hand - M_mean)) < 1e-8,
      sprintf("maxdiff=%.2e, dim(M)=%dx%d", max(abs(M_hand - M_mean)), nrow(M_mean), ncol(M_mean)))

# ---- T5 ---------------------------------------------------------------------
d <- svd(M_mean)$d
say("    singular values of M (K=3): %s", paste(signif(d[1:4], 4), collapse = " "))
check("T5 rank(M) <= K - 1", rank_stats(d)[["numerical_rank"]] == imb$K - 1)

# ---- T6 ---------------------------------------------------------------------
au <- fit_aggpca(imb$X1, imb$X2, imb$Y1, imb$Y2, 2, "unit")
al <- fit_aggpca(imb$X1, imb$X2, imb$Y1, imb$Y2, 2, "ls")
check("T6 aggPCA dims", all(dim(au$s1) == c(30, 2)) && all(dim(au$s2) == c(30, 2)) &&
        all(dim(au$w1) == c(12, 3)) && all(dim(au$w2) == c(10, 3)),
      sprintf("loading blocks %dx%d / %dx%d", nrow(au$w1), ncol(au$w1), nrow(au$w2), ncol(au$w2)))
cen <- function(s, z) apply(s, 2, function(col) tapply(col, z, mean))
dc  <- max(abs(cen(al$s1, imb$z1) - cen(al$s2, imb$z2)))
check("T6 aggPCA(ls): category centroids coincide across modalities", dc < 1e-8,
      sprintf("max centroid diff=%.2e (unit projection: %.3f)", dc,
              max(abs(cen(au$s1, imb$z1) - cen(au$s2, imb$z2)))))
check("T6 aggPCA rank <= K - 1", rank_stats(au$d)[["numerical_rank"]] == imb$K - 1,
      sprintf("sv=%s", paste(signif(au$d, 3), collapse = " ")))

# ---- T7 / T8 (CCA は n > p が必要なので少し大きいデータ) ----------------------
big <- make_tiny(c(60, 40, 30, 20), c(25, 35, 40, 50), seed = 2, p1 = 12, p2 = 10, r = 3)
gk <- fit_gcca_pkg(big$X1, big$X2, big$Y1, big$Y2, 4, 1e-6)
gp <- fit_gcca_pos(big$X1, big$X2, big$Y1, big$Y2, 3, 1e-6)
say("    package gCCA eigenvalues (|rho|, k=4): %s", paste(signif(gk$d, 5), collapse = " "))
say("    gcca_pos canonical values (k=3):       %s", paste(signif(gp$d[1:3], 5), collapse = " "))
c1 <- crossprod(gk$w1); c2 <- crossprod(gk$w2)
check("T7 package gCCA: components 1-2 and 3-4 are the same direction",
      abs(abs(c1[1, 2]) - 1) < 1e-6 && abs(abs(c1[3, 4]) - 1) < 1e-6,
      sprintf("cos(w1_1,w1_2)=%.3f cos(w2_1,w2_2)=%.3f", c1[1, 2], c2[1, 2]))
check("T7 package gCCA: paired component has opposite relative sign across modalities",
      sign(c1[1, 2]) != sign(c2[1, 2]) && sign(c1[3, 4]) != sign(c2[3, 4]))
check("T8 gcca_pos reproduces the package's distinct directions",
      abs(abs(sum(gk$w1[, 1] * gp$w1[, 1])) - 1) < 1e-5 &&
        abs(abs(sum(gk$w1[, 3] * gp$w1[, 2])) - 1) < 1e-5 &&
        abs(abs(sum(gk$w2[, 3] * gp$w2[, 2])) - 1) < 1e-5 &&
        max(abs(gk$d[c(1, 3)] - gp$d[1:2])) < 1e-6,
      sprintf("|cos|=%.6f, %.6f", abs(sum(gk$w1[, 1] * gp$w1[, 1])),
              abs(sum(gk$w1[, 3] * gp$w1[, 2]))))

# ---- T9 ---------------------------------------------------------------------
a <- c(1, 1, 1, 2, 2, 2, 3, 3, 3); b <- c(2, 2, 2, 3, 3, 3, 1, 1, 1)
check("T9 ARI/NMI = 1 for identical partitions", abs(ari_score(a, b) - 1) < 1e-12 &&
        abs(nmi_score(a, b) - 1) < 1e-12)
check("T9 ARI known value", abs(ari_score(c(1, 1, 2, 2), c(1, 2, 1, 2)) - (-0.5)) < 1e-12)
st <- per_class_stats(c("a", "a", "a", "b"), c("a", "a", "b", "b"))
check("T9 per-class recall / F1", all(abs(st$recall - c(1, 0.5)) < 1e-12) &&
        abs(mean(st$f1) - mean(c(0.8, 2 / 3))) < 1e-12)
pr <- knn_predict(bal$X1[, 1:2], bal$X1[, 1:2], bal$z1, 1)
check("T9 kNN transfer onto itself = 1", all(pr == as.character(bal$z1)))
set.seed(1); ca <- cluster_assess(fit_gpls(bal$X1, bal$X2, bal$Y1, bal$Y2, 2)$s1, bal$z1, 3)
say("    tiny guidedPLS ARI = %.3f", ca$ARI)

# ---- T10 --------------------------------------------------------------------
ex <- "output/analysis/noise0.8_seed1/pls_paired/scoreX1.csv"
if (file.exists(ex) && file.exists("output/sim/noise0.8_seed1/X1_paired.csv")) {
  X1p <- as.matrix(read.csv("output/sim/noise0.8_seed1/X1_paired.csv"))
  X2p <- as.matrix(read.csv("output/sim/noise0.8_seed1/X2_paired.csv"))
  # 既存 Figure 2 の成分数 (config.yaml の guidedpls_r; 2026-12 改訂で 5 → 4) に合わせる
  exs <- as.matrix(read.csv(ex)); k_ex <- ncol(exs)
  pp <- fit_pls_paired(X1p, X2p, k_ex)
  check(sprintf("T10 paired PLS replica == existing output (k=%d)", k_ex),
        max(abs(pp$s1 - exs)) < 1e-8)
  X1 <- as.matrix(read.csv("output/sim/noise0.8_seed1/X1.csv"))
  X2 <- as.matrix(read.csv("output/sim/noise0.8_seed1/X2.csv"))
  Y1 <- as.matrix(read.csv("output/sim/noise0.8_seed1/Y_correct_1.csv"))
  Y2 <- as.matrix(read.csv("output/sim/noise0.8_seed1/Y_correct_2.csv"))
  old <- as.matrix(read.csv("output/analysis/noise0.8_seed1/guidedpls_correct/scoreX1.csv"))
  k_old <- min(ncol(old), ncol(Y1) - 1)        # ランク K-1 までの成分だけ比較
  new <- fit_gpls(X1, X2, Y1, Y2, ncol(old))$s1
  dd <- apply(abs(new - old), 2, max)
  check(sprintf("T10 guidedPLS reproduces existing Fig 2 scores (components 1-%d)", k_old),
        max(dd[seq_len(k_old)]) < 1e-8,
        sprintf("per-component maxdiff: %s", paste(signif(dd, 2), collapse = " ")))
} else say("[SKIP] T10 existing outputs not found")

say("ALL TINY TESTS PASSED")
dir.create(dirname(out_log), recursive = TRUE, showWarnings = FALSE)
writeLines(log_lines, out_log)
