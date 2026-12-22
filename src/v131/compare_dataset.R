# =============================================================================
# 1 データセットについて、旧結果 (v1.2.1 / 実験側 fit_aggpca, k_rule = "Km1") と
# v1.3.1 の結果を一対一に照合する
#
#   scores  : スコア (符号は成分ごとに X1 と X2 共通)、特異値、列空間、モダリティ間距離
#   metrics : 保存されている評価値 (metrics.tsv, perclass.tsv) の差
#   assign  : kNN の予測ラベルと k-means のクラスタ割当の不一致件数
#             (旧予測は保存されていないので、旧スコアから同じ評価関数で復元する。
#              復元した旧評価値が保存値と一致することも確認する)
# =============================================================================
# Usage: Rscript src/v131/compare_dataset.R <sim.rds> <old_fit_dir> <old_eval_dir> \
#   <new_fit_dir> <new_eval_dir> <knn_k> <methods,csv> <out_scores.tsv> <out_metrics.tsv> <out_assign.tsv>
# =============================================================================
suppressPackageStartupMessages(library(RANN))
args <- commandArgs(trailingOnly = TRUE)
sim_f <- args[1]; old_fit <- args[2]; old_eval <- args[3]; new_fit <- args[4]; new_eval <- args[5]
knn_k <- as.integer(args[6]); methods <- strsplit(args[7], ",")[[1]]
out_s <- args[8]; out_m <- args[9]; out_a <- args[10]
this_dir <- dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)))
source(file.path(this_dir, "..", "revision", "common.R")); source(file.path(this_dir, "compare_helpers.R"))

sim <- readRDS(sim_f); id <- sim$params[c("exp", "scenario", "noise", "seed")]
seed <- as.integer(id$seed)
osc <- readRDS(file.path(old_fit, "scores.rds")); nsc <- readRDS(file.path(new_fit, "scores.rds"))
osp <- read_tsv(file.path(old_fit, "spectrum.tsv")); nsp <- read_tsv(file.path(new_fit, "spectrum.tsv"))
idc <- function(variant, method) data.frame(exp = id$exp, scenario = id$scenario, noise = id$noise,
  seed = id$seed, variant = variant, method = method, stringsAsFactors = FALSE)

# 旧結果のうち照合対象のキー (variant × method) が新結果とちょうど一致すること
variants <- names(sim$meta)
stopifnot(identical(sort(names(nsc)), sort(variants)), all(variants %in% names(osc)))
for (v in variants) stopifnot(identical(sort(names(nsc[[v]])), sort(methods)), all(methods %in% names(osc[[v]])))

s_rows <- list(); a_rows <- list()
for (variant in variants) for (m in methods) {
  o <- osc[[variant]][[m]]$Km1; n <- nsc[[variant]][[m]]$Km1
  cs <- compare_scores(o$s1, o$s2, n$s1, n$s2)
  # 特異値 (新旧で共通に保存されている成分。旧 spectrum.tsv は先頭 K + 2 個)
  od <- osp[osp$variant == variant & osp$method == m, ]; nd <- nsp[nsp$variant == variant & nsp$method == m, ]
  kk <- ncol(o$s1); dd <- merge(od[, c("comp", "d")], nd[, c("comp", "d")], by = "comp", suffixes = c("_old", "_new"))
  dk <- dd[dd$comp <= kk, ]
  gap <- if (kk > 1) min(abs(diff(dk$d_old[order(dk$comp)])) / dk$d_old[1]) else NA_real_
  s_rows[[length(s_rows) + 1]] <- cbind(idc(variant, m), k = kk, as.data.frame(cs),
    n_d_compared = nrow(dk), d_maxrel = max(abs(dk$d_new - dk$d_old) / dk$d_old),
    d_min_rel_gap = gap, K_meta = sim$meta[[variant]]$K)
  # 予測ラベルとクラスタ割当 (evaluate_revision.R と同じ手順)
  for (lv in names(sim$truth)) {
    z1 <- sim$truth[[lv]]$z1; z2 <- sim$truth[[lv]]$z2; Kt <- sim$truth[[lv]]$K
    km <- function(s) { set.seed(seed)
      if (nrow(unique(s)) < Kt) return(rep(NA_integer_, nrow(s)))
      suppressWarnings(kmeans(s, centers = Kt, nstart = 20, iter.max = 100))$cluster }
    co1 <- km(o$s1); cn1 <- km(n$s1); co2 <- km(o$s2); cn2 <- km(n$s2)
    po12 <- knn_predict(o$s1, o$s2, z1, knn_k); pn12 <- knn_predict(n$s1, n$s2, z1, knn_k)
    po21 <- knn_predict(o$s2, o$s1, z2, knn_k); pn21 <- knn_predict(n$s2, n$s1, z2, knn_k)
    a_rows[[length(a_rows) + 1]] <- cbind(idc(variant, m), truth_level = lv,
      n_x1 = length(z1), n_x2 = length(z2),
      knn_pred_diff_1to2 = sum(po12 != pn12), knn_pred_diff_2to1 = sum(po21 != pn21),
      cluster_diff_X1 = partition_diff(co1, cn1), cluster_diff_X2 = partition_diff(co2, cn2),
      # 復元した旧評価値 (保存値との照合用)
      old_knn_acc_1to2_recomputed = mean(po12 == as.character(z2)),
      old_knn_acc_2to1_recomputed = mean(po21 == as.character(z1)),
      old_ARI_X1_recomputed = ari_score(co1, z1), old_ARI_X2_recomputed = ari_score(co2, z2))
  }
}
S <- do.call(rbind, s_rows); A <- do.call(rbind, a_rows)

# ---- 保存されている評価値の照合 ------------------------------------------------
keys <- c("exp", "scenario", "noise", "seed", "variant", "K_meta", "method", "k_rule", "k_used", "truth_level")
sel <- function(d) d[d$k_rule == "Km1" & d$method %in% methods, ]
om <- sel(read_tsv(file.path(old_eval, "metrics.tsv"))); nm <- read_tsv(file.path(new_eval, "metrics.tsv"))
stopifnot(!anyDuplicated(om[, c(keys, "metric")]), !anyDuplicated(nm[, c(keys, "metric")]))
M <- merge(om, nm, by = c(keys, "metric"), all = TRUE, suffixes = c("_old", "_new"))
M$kind <- "metric"; M$class <- NA; M$direction <- NA
pkeys <- c(keys, "class", "direction")
op <- sel(read_tsv(file.path(old_eval, "perclass.tsv"))); np <- read_tsv(file.path(new_eval, "perclass.tsv"))
stopifnot(!anyDuplicated(op[, pkeys]), !anyDuplicated(np[, pkeys]))
P <- merge(op, np, by = pkeys, all = TRUE, suffixes = c("_old", "_new"))
long <- do.call(rbind, lapply(c("recall", "precision", "f1", "n_target", "n_source"), function(v)
  data.frame(P[, pkeys], metric = paste0("perclass_", v), value_old = P[[paste0(v, "_old")]],
             value_new = P[[paste0(v, "_new")]], kind = "perclass", stringsAsFactors = FALSE)))
M <- rbind(M[, names(long)], long)
M$status <- ifelse(is.na(M$value_old), "missing_old", ifelse(is.na(M$value_new), "missing_new",
                   classify_diff(M$value_new, M$value_old)))
M$absdiff <- abs(M$value_new - M$value_old)

# 復元した旧評価値が保存値と一致するか (予測の復元が旧評価と同じ手順であることの確認)
chk <- merge(A, reshape(om[om$metric %in% c("knn_acc_1to2", "knn_acc_2to1", "ARI_X1", "ARI_X2"),
                           c("variant", "method", "truth_level", "metric", "value")],
                        idvar = c("variant", "method", "truth_level"), timevar = "metric", direction = "wide"),
             by = c("variant", "method", "truth_level"))
A <- chk
A$old_recomputed_maxdiff <- pmax(abs(A$old_knn_acc_1to2_recomputed - A$value.knn_acc_1to2),
                                 abs(A$old_knn_acc_2to1_recomputed - A$value.knn_acc_2to1),
                                 abs(A$old_ARI_X1_recomputed - A$value.ARI_X1),
                                 abs(A$old_ARI_X2_recomputed - A$value.ARI_X2))
A <- A[, !grepl("^value\\.|_recomputed$", names(A))]

write_tsv(S, out_s); write_tsv(M, out_m); write_tsv(A, out_a)
cat(sprintf("%s/%s noise=%s seed=%s: %d fits, score exceed %d, metric rows %d (non-exact %d), pred diff %d, cluster diff %d\n",
            id$exp, id$scenario, id$noise, id$seed, nrow(S), sum(S$n_exceed), nrow(M), sum(M$status != "exact"),
            sum(A$knn_pred_diff_1to2 + A$knn_pred_diff_2to1), sum(A$cluster_diff_X1 + A$cluster_diff_X2)))
