# =============================================================================
# データセットと fit の数え方の確認 (Figure 2 と査読対応実験)。
#   - 入力データ (X1, X2 の組) の数、メタデータの変種、fit の数を区別する
#   - seed と入力の再利用を、ファイルの中身から確かめる
# 中間ファイル (output/) が無い確認は SKIPPED と記録する。
#
# Usage: Rscript src/final/check_datasets.R <Fig2_summary_table.csv> <sim_root> <revision_root> \
#          <revision_tables_dir> <migration_dir> <out_dir>
# =============================================================================
args <- commandArgs(trailingOnly = TRUE)
tab_f <- args[1]; sim_root <- args[2]; rev_root <- args[3]; tab_dir <- args[4]; mig_dir <- args[5]; out_dir <- args[6]
source("src/final/check_helpers.R")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
chk <- data.frame(check = character(0), result = character(0), detail = character(0), stringsAsFactors = FALSE)
rec <- function(check, cond, detail = "") {
  r <- if (is.na(cond)) "SKIPPED" else if (isTRUE(cond)) "PASS" else "FAIL"
  chk[nrow(chk) + 1, ] <<- list(check, r, detail); cat(sprintf("[%s] %s  %s\n", r, check, detail))
}
ov <- data.frame(scope = character(0), item = character(0), count = numeric(0), how_counted = character(0), stringsAsFactors = FALSE)
add <- function(scope, item, count, how) ov[nrow(ov) + 1, ] <<- list(scope, item, count, how)

# ---- Figure 2 ------------------------------------------------------------------
d <- read.csv(tab_f, stringsAsFactors = FALSE)
combos <- unique(d[, c("noise_level", "seed")])
g <- unique(d[grepl("^guidedpls_", d$condition), c("noise_level", "seed", "condition")])
pp <- unique(d[d$condition == "pls_paired", c("noise_level", "seed")])
rec("Figure 2: ノイズ水準 x seed は 20 通り (4 x 5)", nrow(combos) == 20 && length(unique(combos$noise_level)) == 4 && length(unique(combos$seed)) == 5)
rec("Figure 2: guided-PLS の fit は 60 (20 x メタデータ 3 条件)", nrow(g) == 60)
rec("Figure 2: paired PLS の fit は 20", nrow(pp) == 20)
add("Figure 2", "noise level x seed combinations", nrow(combos), "4 noise levels (0.2, 0.4, 0.6, 0.8) x 5 seeds (1-5); each has one unpaired data set (X1, X2) and one paired data set")
add("Figure 2", "distinct seeds", length(unique(combos$seed)), "the same 5 seeds are used at every noise level")
add("Figure 2", "guided-PLS fits", nrow(g), "20 unpaired data sets x 3 metadata conditions (correct, partial, random); guidedPLS 1.3.1, solver = qr")
add("Figure 2", "paired PLS fits", nrow(pp), "20 paired data sets; not recomputed for v1.3.1")

sim_ok <- dir.exists(sim_root) && length(list.dirs(sim_root, recursive = FALSE)) == 20
rdm <- function(noise, seed, f) as.matrix(read.csv(file.path(sim_root, sprintf("noise%s_seed%d", noise, seed), f)))
if (sim_ok) {
  # 同じ seed では、ノイズ水準が違ってもクラスの配置・潜在変数・ラベルは同じか
  same <- sapply(1:5, function(s) {
    h <- lapply(c(0.2, 0.4, 0.6, 0.8), function(n) list(rdm(n, s, "H_truth_1.csv"), rdm(n, s, "labels_1.csv")[, "class"],
                                                     rdm(n, s, "Y_partial_1.csv")))
    all(sapply(h[-1], function(x) identical(x[[1]], h[[1]][[1]]) && identical(x[[2]], h[[1]][[2]]) && identical(x[[3]], h[[1]][[3]])))
  })
  rec("Figure 2: 同じ seed の 4 ノイズ水準は潜在変数・真のラベル・partial のラベルが同一 (違うのは観測ノイズの大きさ)", all(same),
      sprintf("seed %s", paste(which(same), collapse = ",")))
  # partial / random の誤ラベル率 (実測)
  mis <- do.call(rbind, lapply(c(0.2, 0.4, 0.6, 0.8), function(n) do.call(rbind, lapply(1:5, function(s) {
    out <- NULL
    for (m in 1:2) {
      z <- read.csv(file.path(sim_root, sprintf("noise%s_seed%d", n, s), sprintf("labels_%d.csv", m)))$class
      for (q in c("correct", "partial", "random")) {
        y <- max.col(rdm(n, s, sprintf("Y_%s_%d.csv", q, m)), ties.method = "first")
        out <- rbind(out, data.frame(noise = n, seed = s, modality = m, quality = q, mislabelled = mean(y != z),
                                     class_sizes_kept = identical(as.integer(table(factor(y, 1:5))), as.integer(table(factor(z, 1:5))))))
      }
    }
    out }))))
  pr <- mis[mis$quality == "partial", ]; rr <- mis[mis$quality == "random", ]
  rec("Figure 2: partial は各モダリティでちょうど 50% (250 / 500) が別のクラス", all(pr$mislabelled == 0.5), sprintf("%d 個のラベル集合", nrow(pr)))
  rec("Figure 2: partial ではクラスサイズは保たれない (置換は無作為)", !all(pr$class_sizes_kept), sprintf("保たれた集合 %d / %d", sum(pr$class_sizes_kept), nrow(pr)))
  rec("Figure 2: random はラベルの並べ替え (クラスサイズは同じ)", all(rr$class_sizes_kept),
      sprintf("真のラベルと違う割合 %.3f-%.3f (平均 %.3f)", min(rr$mislabelled), max(rr$mislabelled), mean(rr$mislabelled)))
  rec("Figure 2: correct は真のラベル", all(mis$mislabelled[mis$quality == "correct"] == 0))
  ms <- aggregate(mislabelled ~ quality, mis, function(v) c(min = min(v), mean = mean(v), max = max(v)))
  ms <- data.frame(quality = ms$quality, ms$mislabelled); names(ms)[-1] <- c("mislabelled_min", "mislabelled_mean", "mislabelled_max")
  ms$n_label_sets <- as.integer(table(mis$quality)[ms$quality]); write_tsv(ms, file.path(out_dir, "fig2_metadata_mislabel_rates.tsv"))
} else for (x in c("同じ seed の 4 ノイズ水準", "partial の誤ラベル率", "random の規則")) rec(paste("Figure 2:", x), NA, "output/sim がない")

# ---- 査読対応実験 ---------------------------------------------------------------
man <- read.delim(file.path(tab_dir, "manifest_datasets.tsv"), stringsAsFactors = FALSE)
des <- read.delim(file.path(tab_dir, "manifest_design.tsv"), stringsAsFactors = FALSE)
cnt <- read.delim(file.path(mig_dir, "revision_counts.tsv"), stringsAsFactors = FALSE)
EXP <- c(gran_fixed = "A1", gran_matched = "A2", imbalance = "B/C", corruption = "D")
n_in <- table(man$exp)
rec("査読対応: 入力データは A1 60、A2 240、B/C 300、D 80 の計 680",
    identical(as.integer(n_in[names(EXP)]), c(60L, 240L, 300L, 80L)) && nrow(man) == 680 &&
      !any(duplicated(man[, c("exp", "scenario", "noise", "seed")])), paste(sprintf("%s %d", EXP, as.integer(n_in[names(EXP)])), collapse = ", "))
rec("査読対応: seed は 1-20 だけで、全シナリオ・全ノイズ水準で同じ番号を使う", setequal(unique(man$seed), 1:20) && all(table(man$exp, man$scenario, man$noise)[table(man$exp, man$scenario, man$noise) > 0] == 20),
    sprintf("seed の種類 %d; シナリオ x ノイズ水準 %d 通り x 20 seed", length(unique(man$seed)), nrow(unique(man[, c("exp", "scenario", "noise")]))))
nvar <- c(gran_fixed = 4, gran_matched = 1, imbalance = 1, corruption = 12)   # v1.3.1 で fit した変種の数
per_method <- as.integer(n_in[names(EXP)]) * nvar[names(EXP)]
cn <- cnt[match(names(EXP), cnt$exp), ]
rec("査読対応: fit 数 = 入力数 x メタデータの変種数 x 3 手法 = 5,220",
    all(cn$variants == nvar[names(EXP)]) && all(cn$gpls == per_method) && all(cn$aggpca == per_method) && all(cn$aggpca_ls == per_method) &&
      sum(cn$fits_run) == 5220 && cnt$fits_run[cnt$exp == "TOTAL"] == 5220 && all(cn$fits_failed == 0),
    paste(sprintf("%s %d x %d x 3 = %d", EXP, as.integer(n_in[names(EXP)]), nvar[names(EXP)], cn$fits_run), collapse = "; "))
for (e in names(EXP)) {
  add(sprintf("Revision %s (%s)", EXP[[e]], e), "input data sets", as.integer(n_in[[e]]),
      sprintf("%d scenario(s) x %d noise level(s) x 20 seeds", length(unique(man$scenario[man$exp == e])), length(unique(man$noise[man$exp == e]))))
  add(sprintf("Revision %s (%s)", EXP[[e]], e), "metadata variants fitted per data set", nvar[[e]],
      switch(e, gran_fixed = "the same X1, X2 with labels at 4 granularities (K = 3, 5, 10, 20)",
             corruption = "correct, partial, random and 9 mislabelling fractions (0.00-0.80) on the same X1, X2", "one (true labels)"))
  add(sprintf("Revision %s (%s)", EXP[[e]], e), "fits with guidedPLS 1.3.1", cn$fits_run[cn$exp == e], "data sets x variants x 3 methods (gpls, aggpca, aggpca_ls)")
}
add("Revision total", "input data sets", nrow(man), "A1 60 + A2 240 + B/C 300 + D 80")
add("Revision total", "fits with guidedPLS 1.3.1", sum(cn$fits_run), "1,740 per method x 3 methods")
add("Revision total", "distinct seeds", length(unique(man$seed)), "seeds 1-20 are reused in every scenario and noise level; n = 20 per condition, not 680")

# 入力の中身の重なり。X1 と X2 を別々に、丸め誤差の範囲で同じ行列かどうかで比べる
# (D の入力は CSV を経由するので、同じ乱数列でも 1e-14 程度の差がある)。
rds <- file.path(rev_root, man$exp, "sim", sprintf("%s_noise%s_seed%d", man$scenario, man$noise, man$seed), "sim.rds")
if (all(file.exists(rds))) {
  fpr <- function(x) paste(nrow(x), ncol(x), signif(sum(x), 9), signif(sum(x^2), 9))
  f1 <- f2 <- z1h <- z2h <- character(length(rds)); id_fig2 <- logical(0); obs <- NULL
  for (i in seq_along(rds)) {
    s <- readRDS(rds[i]); x <- s$X1
    f1[i] <- fpr(s$X1); f2[i] <- fpr(s$X2)
    tr <- s$truth[[length(s$truth)]]; z1h[i] <- paste(tr$z1, collapse = ""); z2h[i] <- paste(tr$z2, collapse = "")
    if (man$exp[i] == "corruption") {
      obs <- rbind(obs, data.frame(noise = man$noise[i], seed = man$seed[i],
                                   frac0_is_correct = identical(s$meta$frac0.00$m1, s$meta$correct$m1) && identical(s$meta$frac0.00$m2, s$meta$correct$m2),
                                   partial_is_frac50 = identical(s$meta$partial$m1, s$meta$frac0.50$m1),
                                   partial_rate = mean(s$meta$partial$m1 != s$truth[[1]]$z1), frac50_rate = mean(s$meta$frac0.50$m1 != s$truth[[1]]$z1)))
      if (man$seed[i] <= 5 && sim_ok)
        id_fig2 <- c(id_fig2, identical(unname(x), unname(rdm(man$noise[i], man$seed[i], "X1.csv"))) &&
                       identical(unname(s$X2), unname(rdm(man$noise[i], man$seed[i], "X2.csv"))) &&
                       identical(s$meta$partial$m1, max.col(rdm(man$noise[i], man$seed[i], "Y_partial_1.csv"), ties.method = "first")))
    }
  }
  grp <- paste(man$exp, man$scenario)
  # 重なりの一覧: 同じ指紋を持つ入力の組を、実際の行列の差で確かめる
  reuse <- NULL
  for (w in c("X1", "X2")) {
    f <- if (w == "X1") f1 else f2; zh <- if (w == "X1") z1h else z2h
    for (k in unique(f[duplicated(f)])) {
      ii <- which(f == k)
      a <- readRDS(rds[ii[1]])[[w]]
      for (j in ii[-1]) {
        b <- readRDS(rds[j])[[w]]
        reuse <- rbind(reuse, data.frame(matrix = w, input_a = grp[ii[1]], input_b = grp[j], noise = man$noise[j], seed = man$seed[j],
                                         same_seed_and_noise = man$seed[ii[1]] == man$seed[j] && man$noise[ii[1]] == man$noise[j],
                                         same_true_labels = zh[ii[1]] == zh[j], max_abs_diff = max(abs(unname(a) - unname(b))), stringsAsFactors = FALSE))
      }
    }
  }
  both <- paste(f1, f2); n_distinct <- length(unique(both))
  if (is.null(reuse)) reuse <- data.frame(matrix = character(0), input_a = character(0), input_b = character(0), n_pairs = integer(0))
  rs <- do.call(rbind, lapply(split(reuse, paste(reuse$matrix, reuse$input_a, reuse$input_b, reuse$noise)), function(g)
    data.frame(matrix = g$matrix[1], input_a = g$input_a[1], input_b = g$input_b[1], noise = g$noise[1], n_pairs = nrow(g),
               seeds = sprintf("%d-%d", min(g$seed), max(g$seed)), all_same_seed_and_noise = all(g$same_seed_and_noise),
               all_same_true_labels = all(g$same_true_labels), max_abs_diff = num(max(g$max_abs_diff)), stringsAsFactors = FALSE)))
  rs <- rs[order(rs$input_a, rs$matrix, rs$noise), ]; rownames(rs) <- NULL
  write_tsv(rs, file.path(out_dir, "revision_input_reuse.tsv"))
  rec("査読対応: 行列の重なりはすべて同じ seed・同じノイズ水準・同じ真のラベルの入力どうし (同じ乱数列から生じたもの)",
      all(reuse$same_seed_and_noise & reuse$same_true_labels) && all(reuse$max_abs_diff < 1e-12),
      sprintf("X1 が同じ組 %d、X2 が同じ組 %d、最大の差 %.1e", sum(reuse$matrix == "X1"), sum(reuse$matrix == "X2"), max(reuse$max_abs_diff)))
  rec("査読対応: X1 と X2 の両方が同じ入力の組を数える (680 入力のうち別のデータは何組か)", TRUE,
      sprintf("別のデータ %d 組; 重なりは %s", n_distinct,
              paste(unique(sprintf("%s = %s", reuse$input_a[reuse$matrix == "X2"], reuse$input_b[reuse$matrix == "X2"])), collapse = ", ")))
  if (length(id_fig2)) rec("査読対応 D の seed 1-5 (20 入力) は Figure 2 の 20 データと同一 (X1, X2, partial のラベル)", length(id_fig2) == 20 && all(id_fig2), sprintf("%d / %d", sum(id_fig2), length(id_fig2)))
  else rec("査読対応 D の seed 1-5 (20 入力) は Figure 2 の 20 データと同一 (X1, X2, partial のラベル)", NA, "output/sim がない")
  rec("査読対応 D: frac0.00 のラベルは correct と同一 (80 入力すべて)", all(obs$frac0_is_correct), "同じ入力・同じラベルの fit が手法ごとに 80、計 240 ある")
  rec("査読対応 D: partial と frac0.50 はどちらも誤ラベル率 50% だが別の乱数による別のラベル", all(obs$partial_rate == 0.5 & obs$frac50_rate == 0.5) && !any(obs$partial_is_frac50))
  add("Revision total", "numerically distinct (X1, X2) data sets", n_distinct, "inputs whose X1 and X2 both coincide (to rounding) with another input are counted once; see revision_input_reuse.tsv")
  add("Revision D (corruption)", "data sets shared with Figure 2", sum(id_fig2), "seeds 1-5 at the 4 noise levels are the same X1, X2 and labels as the Figure 2 data")
  add("Revision D (corruption)", "fits that repeat another fit's input", 3 * sum(obs$frac0_is_correct), "variant frac0.00 has the same labels as variant correct (80 data sets x 3 methods)")
} else for (x in c("行列の重なり", "D の seed 1-5 は Figure 2 と同一", "frac0.00 は correct と同一")) rec(paste("査読対応:", x), NA, "output/revision の sim.rds がない")

# frac0.00 と correct の評価値が同じであること (公開の表から)
mp <- file.path(tab_dir, "metrics_per_seed.tsv.gz")
if (file.exists(mp)) {
  m <- read.delim(gzfile(mp), stringsAsFactors = FALSE)
  m <- m[m$exp == "corruption" & m$k_rule == "Km1" & m$method %in% c("gpls", "aggpca", "aggpca_ls") & m$variant %in% c("correct", "frac0.00"), ]
  w <- reshape(m[, c("noise", "seed", "method", "metric", "variant", "value")], idvar = c("noise", "seed", "method", "metric"), timevar = "variant", direction = "wide")
  rec("査読対応 D: frac0.00 と correct の評価値は全行で同じ (公開の表)", all(w$value.correct == w[["value.frac0.00"]]), sprintf("%d 行", nrow(w)))
}

write_tsv(ov, file.path(out_dir, "datasets_overview.tsv")); write_tsv(chk, file.path(out_dir, "datasets_checks.tsv"))
cat(sprintf("\nData sets: %d checks, %d failed, %d skipped\n", nrow(chk), sum(chk$result == "FAIL"), sum(chk$result == "SKIPPED")))
if (any(chk$result == "FAIL")) quit(status = 1)
