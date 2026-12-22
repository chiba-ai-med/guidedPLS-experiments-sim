# =============================================================================
# Figure 2 の検算。作図コード (src/plot_figure2.R) を読み込まず、公開している表
# (Fig2_summary_table.csv) と中間ファイルから、上流から順に確かめる。
#   S1 表の形 → S2 スコア → S3 評価値 (kNN) → S4 集計 (2b, 2c) → S5 2a → S6 図の文字
# 中間ファイル (output/) が無い段階は SKIPPED と記録する (合格にしない)。
#
# Usage: Rscript src/final/check_fig2.R <Fig2_summary_table.csv> <metrics.csv> <sim_root> \
#          <paired_analysis_root> <guided_analysis_root> <migration_dir> <fig_dir> <out_dir>
# =============================================================================
args <- commandArgs(trailingOnly = TRUE)
tab_f <- args[1]; met_f <- args[2]; sim_root <- args[3]; paired_root <- args[4]
guided_root <- args[5]; mig_dir <- args[6]; fig_dir <- args[7]; out_dir <- args[8]
source("src/final/check_helpers.R")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

chk <- data.frame(stage = character(0), check = character(0), result = character(0), detail = character(0),
                  stringsAsFactors = FALSE)
rec <- function(stage, check, cond, detail = "") {
  r <- if (is.na(cond)) "SKIPPED" else if (isTRUE(cond)) "PASS" else "FAIL"
  chk[nrow(chk) + 1, ] <<- list(stage, check, r, detail)
  cat(sprintf("[%s] %s: %s  %s\n", r, stage, check, detail))
}

CONDS  <- c("pls_paired", "guidedpls_correct", "guidedpls_partial", "guidedpls_random")   # 図の並び
NOISE  <- c(0.2, 0.4, 0.6, 0.8); SEEDS <- 1:5
METRICS <- c("ARI_X1", "ARI_X2", "NMI_X1", "NMI_X2", "silhouette_X1", "silhouette_X2",
             "latent_cor_X1", "latent_cor_X2", "knn_acc_1to2", "knn_acc_2to1", "knn_acc_mean")
KEYS <- c("noise_level", "seed", "condition")
KNN_K <- 5; N_CLASS <- 5; N_COMP <- 4; N_SAMPLE <- 500

# ---- S1: 表の形 --------------------------------------------------------------
d <- read.csv(tab_f, stringsAsFactors = FALSE)
p <- check_design(d, list(noise_level = NOISE, seed = SEEDS, condition = CONDS, metric = METRICS))
rec("S1 table", "条件 x noise x seed x 指標が一意で欠損なし (4 x 4 x 5 x 11 = 880 行)",
    nrow(p) == 0 && nrow(d) == 880, sprintf("%d 行, 問題 %d 件", nrow(d), nrow(p)))
if (nrow(p)) write_tsv(p, file.path(out_dir, "fig2_table_problems.tsv"))
rec("S1 table", "knn_acc_mean は 2 方向の平均", knn_mean_gap(d, KEYS) < 1e-12, sprintf("最大の差 %.1e", knn_mean_gap(d, KEYS)))
rng <- range(d$value[grepl("^ARI|^NMI|^knn", d$metric)])
rec("S1 table", "ARI / NMI / kNN 精度は [-1, 1] の範囲 (上限 1 を超えない)", rng[2] <= 1 && rng[1] >= -1, sprintf("%.4f - %.4f", rng[1], rng[2]))
if (file.exists(met_f)) {
  m <- read.csv(met_f, stringsAsFactors = FALSE)
  mm <- merge(d, m, by = c(KEYS, "metric"), suffixes = c(".table", ".input"))
  rec("S1 table", "公開の表は作図の入力 (metrics.csv) と同じ値", nrow(mm) == 880 && all(mm$value.table == mm$value.input),
      sprintf("%d 行を照合, 最大の差 %.1e", nrow(mm), max(abs(mm$value.table - mm$value.input))))
} else rec("S1 table", "公開の表は作図の入力 (metrics.csv) と同じ値", NA, "metrics.csv がない")

# ---- S2 / S3: スコアと kNN 精度 ----------------------------------------------
score_dir <- function(noise, seed, cond)
  file.path(if (cond == "pls_paired") paired_root else guided_root, sprintf("noise%s_seed%d", noise, seed), cond)
labels_of <- function(noise, seed, cond) {
  sd <- file.path(sim_root, sprintf("noise%s_seed%d", noise, seed))
  if (cond == "pls_paired") { z <- read.csv(file.path(sd, "labels_paired.csv"))$class; list(z1 = z, z2 = z) }
  else list(z1 = read.csv(file.path(sd, "labels_1.csv"))$class, z2 = read.csv(file.path(sd, "labels_2.csv"))$class)
}
grid <- expand.grid(noise = NOISE, seed = SEEDS, condition = CONDS, stringsAsFactors = FALSE)
have <- file.exists(file.path(mapply(score_dir, grid$noise, grid$seed, grid$condition), "scoreX1.csv")) &
        file.exists(file.path(sim_root, sprintf("noise%s_seed%d", grid$noise, grid$seed), "labels_1.csv"))
if (all(have)) {
  info <- lapply(seq_len(nrow(grid)), function(i) {
    g <- grid[i, ]; sd <- score_dir(g$noise, g$seed, g$condition)
    s1 <- as.matrix(read.csv(file.path(sd, "scoreX1.csv"))); s2 <- as.matrix(read.csv(file.path(sd, "scoreX2.csv")))
    z <- labels_of(g$noise, g$seed, g$condition)
    ri <- file.path(sd, "run_info.tsv")
    ver <- solver <- NA_character_
    if (file.exists(ri)) { r <- readLines(ri); ver <- strsplit(r[grepl("^guidedPLS\t", r)], "\t")[[1]][2]
                           solver <- sub("^solver\t", "", r[grepl("^solver\t", r)]) }
    data.frame(g, n1 = nrow(s1), n2 = nrow(s2), k1 = ncol(s1), k2 = ncol(s2),
               n_class = length(unique(c(z$z1, z$z2))), finite = all(is.finite(s1)) && all(is.finite(s2)),
               guidedPLS = ver, solver = solver,
               knn_1to2 = knn_transfer_bruteforce(s1, s2, z$z1, z$z2, KNN_K),
               knn_2to1 = knn_transfer_bruteforce(s2, s1, z$z2, z$z1, KNN_K), stringsAsFactors = FALSE)
  })
  info <- do.call(rbind, info)
  rec("S2 scores", "80 条件のスコアが 500 x 4、5 クラス、有限",
      all(info$n1 == N_SAMPLE & info$n2 == N_SAMPLE & info$k1 == N_COMP & info$k2 == N_COMP & info$n_class == N_CLASS & info$finite),
      sprintf("%d 条件", nrow(info)))
  gi <- info[info$condition != "pls_paired", ]
  rec("S2 scores", "guided-PLS の 60 fit は guidedPLS 1.3.1、solver = qr (各 fit の実行記録)",
      nrow(gi) == 60 && all(gi$guidedPLS == "1.3.1") && all(gi$solver == "qr"),
      sprintf("%d fit; 版 %s; solver %s", nrow(gi), paste(unique(gi$guidedPLS), collapse = ","), paste(unique(gi$solver), collapse = ",")))
  kk <- merge(info, reshape(d[grepl("^knn", d$metric), ], idvar = KEYS, timevar = "metric", direction = "wide"),
              by.x = c("noise", "seed", "condition"), by.y = KEYS)
  gap <- max(abs(kk$knn_1to2 - kk$value.knn_acc_1to2), abs(kk$knn_2to1 - kk$value.knn_acc_2to1),
             abs((kk$knn_1to2 + kk$knn_2to1) / 2 - kk$value.knn_acc_mean))
  rec("S3 metrics", "kNN 精度をスコアから別実装 (総当たり) で再計算して表と一致", nrow(kk) == 80 && gap < 1e-12,
      sprintf("%d 条件 x 3 値, 最大の差 %.1e", nrow(kk), gap))
} else {
  rec("S2 scores", "80 条件のスコアが 500 x 4、5 クラス、有限", NA, sprintf("スコアまたはラベルがない (%d / 80 条件)", sum(!have)))
  rec("S2 scores", "guided-PLS の 60 fit は guidedPLS 1.3.1、solver = qr (各 fit の実行記録)", NA, "同上")
  rec("S3 metrics", "kNN 精度をスコアから別実装 (総当たり) で再計算して表と一致", NA, "同上")
}

# ---- S4: 集計 (Fig. 2b, 2c) ---------------------------------------------------
ord <- function(x) x[order(match(x$condition, CONDS)), ]
b <- mean_sd(d[d$metric %in% c("ARI_X1", "NMI_X1", "knn_acc_mean"), ], c("metric", "condition"))
b <- b[order(match(b$metric, c("ARI_X1", "NMI_X1", "knn_acc_mean")), match(b$condition, CONDS)), ]
b$lower <- b$mean - b$sd; b$upper <- b$mean + b$sd
b$error_bar <- "mean +/- sample SD over 4 noise levels x 5 seeds (not a 95% CI)"
rec("S4 aggregate", "2b の各棒は 20 値 (4 noise x 5 seed)", all(b$n == 20), sprintf("%d 本", nrow(b)))
cc <- mean_sd(d[d$metric == "knn_acc_mean", ], c("condition", "noise_level"))
cc <- cc[order(match(cc$condition, CONDS), cc$noise_level), ]
cc$lower <- cc$mean - cc$sd; cc$upper <- cc$mean + cc$sd
cc$error_bar <- "mean +/- sample SD over 5 seeds (not a 95% CI)"
rec("S4 aggregate", "2c の各点は 5 値 (5 seed)", all(cc$n == 5), sprintf("%d 点", nrow(cc)))
over <- b[b$upper > 1, c("metric", "condition", "upper")]
rec("S4 aggregate", "平均 + SD が 1 を超える棒を記録 (値は切らない)", TRUE,
    if (nrow(over)) paste(sprintf("%s %s %.3f", over$metric, over$condition, over$upper), collapse = "; ") else "なし")
fmt_cols <- function(x) { for (n in c("mean", "sd", "lower", "upper")) x[[n]] <- num(x[[n]]); x }
write_tsv(fmt_cols(b),  file.path(out_dir, "fig2b_bars.tsv"))
write_tsv(fmt_cols(cc), file.path(out_dir, "fig2c_points.tsv"))

# 照合用の値 (依頼文に書かれた概数)。出力の表には使わない。小数 3 桁に丸めた値として比べる。
# 平均が 0.2795 のようにちょうど境目になる条件があるので、差は 0.0005 以下 (境目を含む) で判定する。
REF_TOL <- 5e-4 + 1e-9
REF_2B <- c(pls_paired = 0.965, guidedpls_correct = 0.986, guidedpls_partial = 0.903, guidedpls_random = 0.280)
REF_2C <- c(pls_paired = 0.902, guidedpls_correct = 0.969, guidedpls_partial = 0.793, guidedpls_random = 0.234)
kb <- b[b$metric == "knn_acc_mean", ]; kc <- cc[cc$noise_level == 0.8, ]
rec("S4 aggregate", "2b の kNN 平均が照合用の概数と小数 3 桁で一致",
    all(abs(kb$mean[match(names(REF_2B), kb$condition)] - REF_2B) <= REF_TOL),
    paste(sprintf("%.4f", kb$mean[match(names(REF_2B), kb$condition)]), collapse = " / "))
rec("S4 aggregate", "2c の noise 0.8 の kNN 平均が照合用の概数と小数 3 桁で一致",
    all(abs(kc$mean[match(names(REF_2C), kc$condition)] - REF_2C) <= REF_TOL),
    paste(sprintf("%.4f", kc$mean[match(names(REF_2C), kc$condition)]), collapse = " / "))

# ---- S5: Fig. 2a ---------------------------------------------------------------
# 作図コードの選び方: sim_root の中でノイズ最大のディレクトリのうち先頭 (名前順)
sims <- basename(list.dirs(sim_root, recursive = FALSE))
rep_noise <- 0.8; rep_seed <- 1
if (length(sims)) {
  ns <- as.numeric(sub("_seed.*", "", sub("^noise", "", sims)))
  rep_sim <- sims[which.max(ns)]
  rec("S5 Fig. 2a", "代表例は noise 0.8、seed 1", identical(rep_sim, "noise0.8_seed1"), rep_sim)
  a <- do.call(rbind, lapply(CONDS, function(cond) {
    sd <- score_dir(rep_noise, rep_seed, cond); z <- labels_of(rep_noise, rep_seed, cond)
    s1 <- as.matrix(read.csv(file.path(sd, "scoreX1.csv"))); s2 <- as.matrix(read.csv(file.path(sd, "scoreX2.csv")))
    d2 <- centroid_distance(s1, s2, z$z1, z$z2, 1:2); d4 <- centroid_distance(s1, s2, z$z1, z$z2, 1:N_COMP)
    data.frame(condition = cond, noise_level = rep_noise, seed = rep_seed, n_x1 = nrow(s1), n_x2 = nrow(s2),
               n_classes = length(d2), components_fitted = ncol(s1), components_shown = "LV1, LV2",
               centroid_dist_shown_2d = mean(d2), centroid_dist_all_4d = mean(d4), stringsAsFactors = FALSE)
  }))
  rec("S5 Fig. 2a", "5 クラス、4 成分のうち LV1-LV2 を表示", all(a$n_classes == N_CLASS & a$components_fitted == N_COMP))
  # 図中の注記 (PDF の文字) と、表示 2 成分での重心距離を比べる
  pdf_a <- file.path(fig_dir, "Fig2A_latent_scatter.pdf")
  txt <- if (file.exists(pdf_a) && nzchar(Sys.which("pdftotext"))) system2("pdftotext", c("-layout", pdf_a, "-"), stdout = TRUE) else character(0)
  shown <- as.numeric(unlist(regmatches(paste(txt, collapse = " "), gregexpr("(?<=centroid\\|\\| = )[0-9.]+", paste(txt, collapse = " "), perl = TRUE))))
  if (length(shown) == 4) {
    a$annotation_in_figure <- shown
    rec("S5 Fig. 2a", "図中の重心距離は表示 2 成分 (LV1-LV2) の値", all(abs(round(a$centroid_dist_shown_2d, 2) - shown) < 1e-9),
        sprintf("図: %s; 2 成分: %s; 4 成分: %s", paste(shown, collapse = " / "),
                paste(sprintf("%.4f", a$centroid_dist_shown_2d), collapse = " / "), paste(sprintf("%.4f", a$centroid_dist_all_4d), collapse = " / ")))
    rec("S5 Fig. 2a", "4 成分での重心距離は図中の値と別 (注記は 2 成分の量)", any(abs(round(a$centroid_dist_all_4d, 2) - shown) > 1e-9))
  } else rec("S5 Fig. 2a", "図中の重心距離は表示 2 成分 (LV1-LV2) の値", NA, "PDF から注記を読めない")
  sf <- file.path(mig_dir, "fig2_sign_flips.tsv")
  if (file.exists(sf)) {
    f <- read.delim(sf); f <- f[f$noise == rep_noise & f$seed == rep_seed, ]
    a$sign_flipped_components_vs_v120 <- f$n_flip[match(a$condition, f$condition)]
    # この表は反転のあった fit だけを載せている (summarize_comparison.R)。載っていなければ 0。
    # paired PLS は再計算していないので 0。
    a$sign_flipped_components_vs_v120[is.na(a$sign_flipped_components_vs_v120)] <- 0
    sc <- read.delim(file.path(mig_dir, "fig2_scores.tsv"))
    rec("S5 Fig. 2a", "旧版 (v1.2.0) との違いは成分の符号反転だけ (migration の記録: 許容超過 0、X1 と X2 で符号の食い違い 0)",
        sum(sc$exceed_tol) == 0 && sum(sc$sign_mismatch_between_modalities) == 0,
        paste(sprintf("%s %d/4", a$condition, a$sign_flipped_components_vs_v120), collapse = "; "))
  }
  for (n in c("centroid_dist_shown_2d", "centroid_dist_all_4d")) a[[n]] <- num(a[[n]])
  write_tsv(a, file.path(out_dir, "fig2a_representative.tsv"))
} else rec("S5 Fig. 2a", "代表例は noise 0.8、seed 1", NA, "sim_root がない")

# ---- S6: 図の文字 ---------------------------------------------------------------
pdf_words <- function(f) if (file.exists(f) && nzchar(Sys.which("pdftotext"))) paste(system2("pdftotext", c(f, "-"), stdout = TRUE), collapse = " ") else NA
wa <- pdf_words(file.path(fig_dir, "Fig2A_latent_scatter.pdf")); wb <- pdf_words(file.path(fig_dir, "Fig2B_metric_bars.pdf"))
wc <- pdf_words(file.path(fig_dir, "Fig2C_noise_sweep.pdf"));   wl <- pdf_words(file.path(fig_dir, "Fig2_legend_methods.pdf"))
has <- function(w, pats) if (is.na(w)) NA else all(sapply(pats, grepl, x = w, fixed = TRUE))
pos <- function(w, pats) sapply(pats, function(p) regexpr(p, w, fixed = TRUE)[1])
rec("S6 figure text", "2a: 4 パネルが図の並び順、軸は LV1 / LV2", if (is.na(wa)) NA else has(wa, c(CONDS, "LV1", "LV2")) && !is.unsorted(pos(wa, CONDS)))
rec("S6 figure text", "2b: ARI / NMI / kNN accuracy のパネル、縦軸 score", has(wb, c("ARI", "NMI", "kNN accuracy", "score")))
rec("S6 figure text", "2c: 横軸 noise level (0.2-0.8)、縦軸 kNN accuracy", has(wc, c("noise level", "kNN accuracy", "0.2", "0.4", "0.6", "0.8")))
rec("S6 figure text", "手法の凡例が図の並び順", if (is.na(wl)) NA else has(wl, CONDS) && !is.unsorted(pos(wl, CONDS)))

write_tsv(chk, file.path(out_dir, "fig2_checks.tsv"))
cat(sprintf("\nFigure 2: %d checks, %d failed, %d skipped\n", nrow(chk), sum(chk$result == "FAIL"), sum(chk$result == "SKIPPED")))
if (any(chk$result == "FAIL")) quit(status = 1)
