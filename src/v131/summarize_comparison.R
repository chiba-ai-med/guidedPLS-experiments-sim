# =============================================================================
# 旧結果と v1.3.1 の照合結果をまとめる (追跡用の小さな表)
#   revision_counts.tsv        : 再計算した fit の件数と manifest との照合
#   revision_scores.tsv        : スコア・特異値の差 (実験 × 手法)
#   revision_metrics.tsv       : 評価値の差の分類 (実験 × 手法 × 指標)
#   revision_assignments.tsv   : kNN 予測と k-means 割当の不一致件数
#   revision_exceptions.tsv    : 許容誤差を超えた評価値、割当が変わった条件 (全行)
#   fig2_*.tsv                 : Figure 2 の同じ表
# =============================================================================
# Usage: Rscript src/v131/summarize_comparison.R <v131_revision_dir> <manifest_datasets.tsv> \
#   <config_revision.yaml> <methods,csv> <fig2_compare_dir> <out_dir>
# =============================================================================
suppressPackageStartupMessages(library(data.table))
args <- commandArgs(trailingOnly = TRUE)
vrev <- args[1]; man_f <- args[2]; cfg <- yaml::read_yaml(args[3]); methods <- strsplit(args[4], ",")[[1]]
fig2_dir <- args[5]; out_dir <- args[6]
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
wr <- function(dt, nm) fwrite(dt, file.path(out_dir, nm), sep = "\t", na = "NA")
rdall <- function(pat) rbindlist(lapply(Sys.glob(file.path(vrev, "*", "compare", "*", pat)), fread,
                                        sep = "\t", na.strings = "NA"), fill = TRUE)
S <- rdall("scores.tsv"); M <- rdall("metrics.tsv"); A <- rdall("assign.tsv")
man <- fread(man_f, sep = "\t"); fs <- fread(file.path(vrev, "tables_new", "fit_stats.tsv"), sep = "\t")

# ---- 件数: manifest (680 データセット) × variant × 手法 と一対一か -------------
dk <- c("exp", "scenario", "noise", "seed")
stopifnot(!anyDuplicated(S, by = c(dk, "variant", "method")), !anyDuplicated(fs, by = c(dk, "variant", "method")))
cnt <- merge(man[, .(datasets_manifest = .N), by = exp],
             S[, .(datasets_compared = uniqueN(paste(scenario, noise, seed)), variants = uniqueN(variant)), by = exp], by = "exp")
cnt <- merge(cnt, dcast(S[, .N, by = .(exp, method)], exp ~ method, value.var = "N"), by = "exp")
cnt <- merge(cnt, fs[, .(fits_run = .N, fits_failed = sum(status != "ok"), fits_with_warnings = sum(n_warnings > 0),
                         fits_with_empty_category = sum(n_empty_x1 + n_empty_x2 > 0),
                         categories_all_used = all(n_cat_used == K_meta)), by = exp], by = "exp")
tot <- cnt[, c(list(exp = "TOTAL"), lapply(.SD, function(x) if (is.logical(x)) all(x) else sum(x))), .SDcols = -"exp"]
tot$variants <- NA
wr(rbind(cnt, tot), "revision_counts.tsv")
stopifnot(all(cnt$datasets_manifest == cnt$datasets_compared), nrow(S) == nrow(fs))

# ---- スコア -------------------------------------------------------------------
sc <- S[, .(fits = .N, components = sum(k), components_sign_flipped = sum(n_flip),
            sign_mismatch_between_modalities = sum(sign_mismatch),
            elements = sum(n_elem), exact = sum(n_exact), within_tol = sum(n_within), exceed_tol = sum(n_exceed),
            nonfinite = sum(n_nonfinite), score_maxabs = max(maxabs_s1, maxabs_s2), score_maxrel = max(maxrel),
            d_maxrel = max(d_maxrel), d_min_rel_gap = min(d_min_rel_gap, na.rm = TRUE),
            subspace_sin_max = max(subspace_sin_s1, subspace_sin_s2),
            crossdist_maxabs = max(crossdist_maxabs), crossdist_maxrel = max(crossdist_maxrel)), by = .(exp, method)]
wr(sc, "revision_scores.tsv")

# ---- 評価値 -------------------------------------------------------------------
M[, metric_group := fifelse(kind == "perclass", metric, metric)]
mt <- M[, .(rows = .N, exact = sum(status == "exact"), within_tol = sum(status == "within"),
            exceed_tol = sum(status == "exceed"), nonfinite = sum(status == "nonfinite"),
            missing = sum(status %in% c("missing_old", "missing_new")),
            maxabs = max(absdiff, na.rm = TRUE)), by = .(exp, method, metric)]
wr(mt[order(exp, method, metric)], "revision_metrics.tsv")

# ---- 予測ラベルとクラスタ割当 ---------------------------------------------------
as_ <- A[, .(comparisons = .N, knn_labels = sum(n_x1 + n_x2),
             knn_pred_changed = sum(knn_pred_diff_1to2 + knn_pred_diff_2to1),
             conditions_with_pred_change = sum(knn_pred_diff_1to2 + knn_pred_diff_2to1 > 0),
             cluster_assign_changed = sum(cluster_diff_X1 + cluster_diff_X2, na.rm = TRUE),
             conditions_with_cluster_change = sum(cluster_diff_X1 + cluster_diff_X2 > 0, na.rm = TRUE),
             old_recomputed_vs_stored_maxdiff = max(old_recomputed_maxdiff, na.rm = TRUE)), by = .(exp, method)]
wr(as_, "revision_assignments.tsv")

# ---- 例外 (全行) ----------------------------------------------------------------
ex1 <- M[!status %in% c("exact", "within")]
ex2 <- A[knn_pred_diff_1to2 + knn_pred_diff_2to1 + cluster_diff_X1 + cluster_diff_X2 > 0]
ex2 <- merge(ex2, S[, .(exp, scenario, noise, seed, variant, method, score_maxabs = pmax(maxabs_s1, maxabs_s2),
                        crossdist_maxabs, n_exceed)], by = c(dk, "variant", "method"))
wr(ex1, "revision_exceptions_metrics.tsv"); wr(ex2, "revision_exceptions_assignments.tsv")

# ---- Figure 2 -------------------------------------------------------------------
f <- function(nm) fread(file.path(fig2_dir, nm), sep = "\t", na.strings = "NA")
FS <- f("scores.tsv"); FM <- f("metrics.tsv"); FA <- f("assign.tsv")
wr(FS[, .(fits = .N, components = sum(k), components_sign_flipped = sum(n_flip),
          sign_mismatch_between_modalities = sum(sign_mismatch), elements = sum(n_elem), exact = sum(n_exact),
          within_tol = sum(n_within), exceed_tol = sum(n_exceed), nonfinite = sum(n_nonfinite),
          score_maxabs = max(maxabs_s1, maxabs_s2), d_maxrel = max(d_maxrel), d_min_rel_gap = min(d_min_rel_gap),
          loading_maxabs = max(loading_maxabs), subspace_sin_max = max(subspace_sin_s1, subspace_sin_s2),
          crossdist_maxabs = max(crossdist_maxabs)), by = condition], "fig2_scores.tsv")
wr(FM[, .(rows = .N, exact = sum(status == "exact"), within_tol = sum(status == "within"),
          exceed_tol = sum(status == "exceed"), missing = sum(grepl("missing", status)),
          maxabs = max(absdiff)), by = .(condition, metric)], "fig2_metrics.tsv")
wr(FA[, .(fits = .N, knn_pred_changed = sum(knn_pred_diff_1to2 + knn_pred_diff_2to1),
          cluster_assign_changed = sum(cluster_diff_X1 + cluster_diff_X2)), by = condition], "fig2_assignments.tsv")
wr(FS[n_flip > 0, .(noise, seed, condition, n_flip)], "fig2_sign_flips.tsv")

cat(sprintf("revision: %d fits compared; score elements exceed %d; metric rows %d (exceed %d, missing %d); kNN labels changed %d; cluster assignments changed %d\n",
            nrow(S), sum(S$n_exceed), nrow(M), sum(M$status == "exceed"), sum(grepl("missing", M$status)),
            sum(as_$knn_pred_changed), sum(as_$cluster_assign_changed)))
cat("Done.\n")
