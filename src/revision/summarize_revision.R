# =============================================================================
# Revision: 統計要約
#   - seed 間の 平均 / SD / 95% 信頼区間 (t 分布)
#   - 同一データセット (同じ seed・同じ入力) 上での guided-PLS との対応のある差
#     (平均差, 95% CI, paired t 検定, Wilcoxon 符号付順位検定, BH 補正)
#   - per-class accuracy, 特異値スペクトル / ランク, 成分ごとの情報量, 計算コスト
#   - 実験条件と乱数 seed の記録 (manifest)
# 出力は plot/Figures/revision/tables/ (version 管理対象)。
#
# Metadata-guided CCA (method が gcca で始まる行) は改訂論文の比較対象から外した
# (docs/revision_simulation_summary.md)。掲載用の表 <out_dir> には含めず、
# 同じ形式の表を <cca_dir> に分けて保存する。計算結果そのものは削除しない。
#   - paired_differences の BH 補正: 掲載用は guided-CCA を除いた比較の中で補正。
#     <cca_dir> 側は全手法を含めた補正 (除外前と同じ値)。
# =============================================================================
# Usage: Rscript src/revision/summarize_revision.R <in_dir> <config.yaml> <out_dir> <cca_dir> \
#   <config_v131.yaml> <old_cost.tsv> [environment_runs.tsv]
#
# 2026-12-22: <in_dir> は src/v131/merge_tables.R の表。gpls / aggpca / aggpca_ls の
# k_rule = "Km1" は guidedPLS v1.3.1 の値、それ以外は 2026-12-08 版 (v1.2.1) の値
# (<in_dir>/provenance.tsv)。計算コスト (実験 E) は v1.3.1 で測り直した値を
# cost_summary.tsv に、v1.2.1 の記録を cost_summary_v1.2.1_reference.tsv に書く。
# =============================================================================

suppressPackageStartupMessages(library(data.table))
args <- commandArgs(trailingOnly = TRUE)
in_dir <- args[1]; cfg_f <- args[2]; out_dir <- args[3]; cca_dir <- args[4]
v131 <- yaml::read_yaml(args[5]); old_cost_f <- args[6]
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(cca_dir, recursive = TRUE, showWarnings = FALSE)
cfg <- yaml::read_yaml(cfg_f)

rd <- function(nm) fread(file.path(in_dir, paste0(nm, ".tsv")), sep = "\t", na.strings = "NA")
is_cca <- function(x) grepl("^gcca", x)
# method 列で掲載用 (guided-CCA 以外) と guided-CCA 用に分けて書き出す
wr <- function(dt, nm) {
  fwrite(dt[!is_cca(method)], file.path(out_dir, nm), sep = "\t", na = "NA")
  fwrite(dt[is_cca(method)],  file.path(cca_dir, nm), sep = "\t", na = "NA")
}
ci <- function(x) {
  x <- x[is.finite(x)]; n <- length(x)
  if (n < 2) return(list(n = n, mean = if (n) mean(x) else NA_real_, sd = NA_real_,
                         ci_lo = NA_real_, ci_hi = NA_real_))
  m <- mean(x); s <- sd(x); h <- qt(0.975, n - 1) * s / sqrt(n)
  list(n = n, mean = m, sd = s, ci_lo = m - h, ci_hi = m + h)
}

# ---- metrics: 平均と 95% CI --------------------------------------------------
m <- rd("metrics")
keys <- c("exp", "scenario", "noise", "variant", "K_meta", "method",
          "k_rule", "k_used", "truth_level", "metric")
summary_dt <- m[, ci(value), by = keys]
wr(summary_dt, "summary.tsv")

# ---- guided-PLS (gpls) との対応のある差 --------------------------------------
main_metrics <- c("ARI_mean", "NMI_mean", "knn_acc_mean", "macroF1_mean", "balanced_acc_mean")
mm  <- m[metric %in% main_metrics & method != "pls_paired"]
pk  <- c("exp", "scenario", "noise", "seed", "variant", "k_rule", "truth_level", "metric")
ref <- mm[method == "gpls", c(pk, "value"), with = FALSE]
setnames(ref, "value", "value_gpls")
pd  <- merge(mm[method != "gpls"], ref, by = pk)
pd[, diff := value - value_gpls]
ptest <- function(d) {
  d <- d[is.finite(d)]; n <- length(d)
  if (n < 3) return(list(n = n, mean_diff = mean(d), ci_lo = NA_real_, ci_hi = NA_real_,
                         p_t = NA_real_, p_wilcoxon = NA_real_, n_better = sum(d > 0),
                         n_worse = sum(d < 0)))
  s <- sd(d); md <- mean(d); h <- qt(0.975, n - 1) * s / sqrt(n)
  p_t <- if (s > 0) 2 * pt(-abs(md / (s / sqrt(n))), n - 1) else if (md == 0) 1 else 0
  p_w <- if (any(d != 0)) suppressWarnings(wilcox.test(d, exact = FALSE)$p.value) else 1
  list(n = n, mean_diff = md, ci_lo = md - h, ci_hi = md + h, p_t = p_t,
       p_wilcoxon = p_w, n_better = sum(d > 0), n_worse = sum(d < 0))
}
paired_dt <- pd[, ptest(diff), by = c("exp", "scenario", "noise", "variant", "K_meta",
                                      "method", "k_rule", "truth_level", "metric")]
bh <- function(dt) {
  dt <- copy(dt)
  dt[, p_t_BH := p.adjust(p_t, "BH"), by = .(exp, metric)]
  dt[, p_wilcoxon_BH := p.adjust(p_wilcoxon, "BH"), by = .(exp, metric)]
  dt
}
fwrite(bh(paired_dt[!is_cca(method)]), file.path(out_dir, "paired_differences.tsv"), sep = "\t", na = "NA")
fwrite(bh(paired_dt)[is_cca(method)],  file.path(cca_dir, "paired_differences.tsv"), sep = "\t", na = "NA")

# ---- seed ごとの主要指標 (生データ; 再解析用) --------------------------------
per_seed <- m[metric %in% c(main_metrics, "knn_acc_1to2", "knn_acc_2to1")]
fwrite(per_seed[!is_cca(method)], file.path(out_dir, "metrics_per_seed.tsv.gz"), sep = "\t", na = "NA")
fwrite(per_seed[is_cca(method)],  file.path(cca_dir, "metrics_per_seed.tsv.gz"), sep = "\t", na = "NA")

# ---- per-class accuracy (不均衡実験) -----------------------------------------
pc <- rd("perclass")[exp == "imbalance"]
pc_dt <- pc[, c(ci(recall), list(f1_mean = mean(f1), precision_mean = mean(precision))),
            by = .(exp, scenario, noise, method, k_rule, direction, class, n_target, n_source)]
wr(pc_dt, "perclass_summary.tsv")

# ---- 特異値スペクトルとランク -------------------------------------------------
sp <- rd("spectrum")
sp[, d_rel := d / d[comp == 1], by = .(exp, scenario, noise, seed, variant, method)]
spec_dt <- sp[, .(n = .N, d_mean = mean(d), d_rel_mean = mean(d_rel), d_rel_sd = sd(d_rel)),
              by = .(exp, scenario, noise, variant, K_meta, method, comp)]
wr(spec_dt, "spectrum_summary.tsv")
rk <- unique(sp[, .(exp, scenario, noise, seed, variant, K_meta, method, rank_bound,
                    numerical_rank, entropy_rank, participation_ratio)])
rank_dt <- rk[, .(n = .N, rank_bound = rank_bound[1],
                  numerical_rank_mean = mean(numerical_rank),
                  numerical_rank_min = min(numerical_rank), numerical_rank_max = max(numerical_rank),
                  entropy_rank_mean = mean(entropy_rank), entropy_rank_sd = sd(entropy_rank),
                  participation_ratio_mean = mean(participation_ratio),
                  participation_ratio_sd = sd(participation_ratio)),
              by = .(exp, scenario, noise, variant, K_meta, method)]
wr(rank_dt, "rank_summary.tsv")

# ---- 成分ごとの情報量 ---------------------------------------------------------
cp <- rd("components")
comp_dt <- cp[, .(n = .N, eta2_X1 = mean(eta2_X1, na.rm = TRUE), eta2_X2 = mean(eta2_X2, na.rm = TRUE),
                  centroid_cor = mean(centroid_cor, na.rm = TRUE)),
              by = .(exp, scenario, noise, variant, K_meta, method, truth_level, comp)]
wr(comp_dt, "components_summary.tsv")

# ---- 計算コスト ---------------------------------------------------------------
fs <- rd("fit_stats")
fs[, r_heap_delta_mb := r_heap_peak_mb - r_heap_base_mb]
fit_dt <- fs[, .(n = .N, n_failed = sum(status != "ok"),
                 time_mean = mean(time_sec), time_sd = sd(time_sec),
                 r_heap_delta_mb_mean = mean(r_heap_delta_mb),
                 r_heap_peak_mb_mean = mean(r_heap_peak_mb),
                 replica_maxdiff = suppressWarnings(max(replica_maxdiff, na.rm = TRUE))),
             by = .(exp, scenario, variant, K_meta, method, k_fit)]
fit_dt[!is.finite(replica_maxdiff), replica_maxdiff := NA]
wr(fit_dt, "fit_cost_summary.tsv")
cost_tab <- function(cost) cost[, .(n = .N, time_mean = mean(time_sec), time_sd = sd(time_sec),
                    rss_peak_mb_mean = mean(rss_peak_mb),
                    rss_fit_delta_mb_mean = mean(rss_peak_mb - rss_before_mb),
                    r_heap_peak_mb_mean = mean(r_heap_peak_mb)),
                by = .(method, p1, p2, n1, n2, K, k)]
cost_dt <- cost_tab(rd("cost"))               # guidedPLS v1.3.1 (2026-12-22 計測)
cost_dt[, package := paste("guidedPLS", v131$guidedpls_version)]
fwrite(cost_dt, file.path(out_dir, "cost_summary.tsv"), sep = "\t", na = "NA")
# v1.2.1 の記録 (2026-12-08 計測)。計測日と負荷が違うので v1.3.1 の値との比は取らない。
cost_old <- cost_tab(fread(old_cost_f, sep = "\t"))[!is_cca(method)]
cost_old[, package := "guidedPLS 1.2.1 (gpls, gpls_irlba) / experiment-side fit_aggpca (aggpca); measured 2026-12-08"]
fwrite(cost_old, file.path(out_dir, "cost_summary_v1.2.1_reference.tsv"), sep = "\t", na = "NA")

# ---- 実験条件と seed の記録 ---------------------------------------------------
man <- unique(m[, .(exp, scenario, noise, seed)])
man[, sim_seed := seed]
man[, generator := ifelse(exp == "corruption", "src/simulate_data.R (existing, unchanged)",
                          "src/revision/simulate_revision.R")]
fwrite(man[order(exp, scenario, noise, seed)], file.path(out_dir, "manifest_datasets.tsv"),
       sep = "\t", na = "NA")
design <- m[!is_cca(method), .(n_seeds = uniqueN(seed), seeds = paste(range(seed), collapse = "-"),
                noise_levels = paste(sort(unique(noise)), collapse = ","),
                variants = paste(unique(variant), collapse = ","),
                methods = paste(unique(method), collapse = ",")), by = .(exp, scenario)]
fwrite(design, file.path(out_dir, "manifest_design.tsv"), sep = "\t", na = "NA")
ver <- file.path(cfg$rlib, "versions.tsv")
v_old <- if (file.exists(ver)) readLines(ver) else character(0)
gp_old <- strsplit(grep("^guidedPLS\t", v_old, value = TRUE), "\t")[[1]]
it_old <- strsplit(grep("^iTensor\t", v_old, value = TRUE), "\t")[[1]]
# v1.3.1 の fit を実行した環境 (各 fit プロセスの記録を collect_environment.R が集めたもの)
env_lines <- if (length(args) >= 7 && file.exists(args[7])) {
  e <- fread(args[7], sep = "\t")
  sprintf("fit environment (v1.3.1)\t%d processes\t%s: %s", e$processes, e$step, e$environment)
} else character(0)
info <- c(sprintf("guidedPLS\t%s\t%s; gpls (solver=%s), aggpca and aggpca_ls (aggrPCA) with k_rule=Km1; Figure 2 guided-PLS; cost (experiment E)",
                  v131$guidedpls_version, v131$guidedpls_sha, v131$solver),
          sprintf("guidedPLS (reused results)\t%s\t%s; replica-based gpls_sqrt / gpls_mean, pls_paired, k_rule=K, spectrum and rank tables, guided-CCA (2026-12-08 run)",
                  gp_old[2], gp_old[3]),
          sprintf("iTensor\t%s\t%s; guided-CCA only", it_old[2], it_old[3]),
          env_lines,
          sprintf("R\t%s\tevaluation, statistics and figures (conda env r-guidedpls)", as.character(getRversion())),
          sprintf("BLAS\t%s\tevaluation, statistics and figures; threads=1", basename(sessionInfo()$BLAS)),
          sprintf("eval_knn_k\t%s\t-", cfg$eval_knn_k),
          sprintf("cca_lambda(default)\t%s\tguided-CCA only (tables in archive_guided_cca/)", cfg$cca_lambda),
          sprintf("tables_written_date\t%s\t-", format(Sys.time(), "%Y-%m-%d")))
writeLines(c("item\tversion_or_value\tnote", info), file.path(out_dir, "manifest_software.tsv"))

cat(sprintf("summary rows: %d (+%d guided-CCA), paired rows: %d (+%d guided-CCA), failed fits: %d\n",
            sum(!is_cca(summary_dt$method)), sum(is_cca(summary_dt$method)),
            sum(!is_cca(paired_dt$method)), sum(is_cca(paired_dt$method)), sum(fs$status != "ok")))
cat("Done.\n")
