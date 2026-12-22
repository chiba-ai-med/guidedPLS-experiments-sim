# =============================================================================
# Figure 2: 旧結果 (guidedPLS v1.2.0, full SVD, k = 4) と v1.3.1 (solver = "qr") の照合
#   guidedpls_correct / partial / random × 4 noise × 5 seeds = 60 fit
#   スコア, 特異値, loading (model.RData), 評価値, kNN 予測と k-means 割当
# =============================================================================
# Usage: Rscript src/v131/compare_fig2.R <sim_root> <old_analysis> <old_eval> \
#   <new_analysis> <new_eval> <knn_k> <out_scores.tsv> <out_metrics.tsv> <out_assign.tsv>
# =============================================================================
suppressPackageStartupMessages(library(RANN))
args <- commandArgs(trailingOnly = TRUE)
sim_root <- args[1]; old_an <- args[2]; old_ev <- args[3]; new_an <- args[4]; new_ev <- args[5]
knn_k <- as.integer(args[6]); out_s <- args[7]; out_m <- args[8]; out_a <- args[9]
this_dir <- dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)))
source(file.path(this_dir, "..", "revision", "common.R")); source(file.path(this_dir, "compare_helpers.R"))

ds_all <- sort(list.dirs(new_an, recursive = FALSE, full.names = FALSE))
conds <- c("guidedpls_correct", "guidedpls_partial", "guidedpls_random")
rd <- function(f) unname(as.matrix(read.csv(f)))
mdl <- function(f) { e <- new.env(); load(f, envir = e); e$out }
S <- list(); M <- list(); A <- list()
for (ds in ds_all) for (cd in conds) {
  noise <- as.numeric(sub("noise([0-9.]+)_seed.*", "\\1", ds)); seed <- as.integer(sub(".*_seed", "", ds))
  od <- file.path(old_an, ds, cd); nd <- file.path(new_an, ds, cd)
  o1 <- rd(file.path(od, "scoreX1.csv")); o2 <- rd(file.path(od, "scoreX2.csv"))
  n1 <- rd(file.path(nd, "scoreX1.csv")); n2 <- rd(file.path(nd, "scoreX2.csv"))
  cs <- compare_scores(o1, o2, n1, n2); k <- ncol(o1)
  mo <- mdl(file.path(od, "model.RData")); mn <- mdl(file.path(nd, "model.RData"))
  sg <- sign(colSums(mo$loadingYX1 * mn$loadingYX1) + colSums(mo$loadingYX2 * mn$loadingYX2)); sg[sg == 0] <- 1
  dold <- mo$res$d[seq_len(k)]
  S[[length(S) + 1]] <- cbind(data.frame(noise = noise, seed = seed, condition = cd, k = k), as.data.frame(cs),
    d_maxrel = max(abs(mn$res$d[seq_len(k)] - dold) / dold),
    d_min_rel_gap = min(abs(diff(dold)) / dold[1]),
    loading_maxabs = max(abs(sweep(mn$loadingYX1, 2, sg, "*") - mo$loadingYX1),
                         abs(sweep(mn$loadingYX2, 2, sg, "*") - mo$loadingYX2)),
    loading_sign_equals_score_sign = all(sg == common_sign(o1, o2, n1, n2)),
    n_d_old = length(mo$res$d), n_d_new = length(mn$res$d))
  em <- merge(read.csv(file.path(old_ev, ds, paste0(cd, ".csv"))),
              read.csv(file.path(new_ev, ds, paste0(cd, ".csv"))),
              by = c("condition", "metric"), all = TRUE, suffixes = c("_old", "_new"))
  em$status <- ifelse(is.na(em$value_old), "missing_old", ifelse(is.na(em$value_new), "missing_new",
                      classify_diff(em$value_new, em$value_old)))
  M[[length(M) + 1]] <- cbind(noise = noise, seed = seed, em, absdiff = abs(em$value_new - em$value_old))
  # 予測ラベルとクラスタ割当 (src/evaluate.R と同じ手順)
  z1 <- read.csv(file.path(sim_root, ds, "labels_1.csv"))$class
  z2 <- read.csv(file.path(sim_root, ds, "labels_2.csv"))$class; K <- length(unique(c(z1, z2)))
  km <- function(s) { set.seed(seed); kmeans(s, centers = K, nstart = 20, iter.max = 100)$cluster }
  A[[length(A) + 1]] <- data.frame(noise = noise, seed = seed, condition = cd,
    knn_pred_diff_1to2 = sum(knn_predict(o1, o2, z1, knn_k) != knn_predict(n1, n2, z1, knn_k)),
    knn_pred_diff_2to1 = sum(knn_predict(o2, o1, z2, knn_k) != knn_predict(n2, n1, z2, knn_k)),
    cluster_diff_X1 = partition_diff(km(o1), km(n1)), cluster_diff_X2 = partition_diff(km(o2), km(n2)))
}
S <- do.call(rbind, S); M <- do.call(rbind, M); A <- do.call(rbind, A)
stopifnot(nrow(S) == length(ds_all) * length(conds), !anyDuplicated(S[, c("noise", "seed", "condition")]))
write_tsv(S, out_s); write_tsv(M, out_m); write_tsv(A, out_a)
cat(sprintf("Figure 2: %d fits; score elements exceed %d (max abs %.3g); sign mismatch %d; metric rows %d: %s; pred diff %d; cluster diff %d\n",
            nrow(S), sum(S$n_exceed), max(S$maxabs_s1, S$maxabs_s2), sum(S$sign_mismatch), nrow(M),
            paste(names(table(M$status)), table(M$status), collapse = ", "),
            sum(A$knn_pred_diff_1to2 + A$knn_pred_diff_2to1), sum(A$cluster_diff_X1 + A$cluster_diff_X2)))
