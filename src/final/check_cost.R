# =============================================================================
# 計算コスト図 (リポジトリ内の名前: FigR4_cost) の検算。
#   正式な計測 (コンテナ、guidedPLS 1.3.1) の 4 サイズ x 4 手法 x 3 回だけを使い、
#   平均・SD・full SVD / thin QR の比を、丸める前の 1 回ごとの値から計算する。
#   図の入力 (cost_summary.tsv) と照合し、旧計測・参考計測が混ざっていないことを確かめる。
# Usage: Rscript src/final/check_cost.R <cost_runs.tsv> <cost_summary.tsv> <native_reference.tsv> \
#          <v1.2.1_reference.tsv> <cost_score_check.tsv> <fig_dir> <out_dir>
# =============================================================================
args <- commandArgs(trailingOnly = TRUE)
runs_f <- args[1]; sum_f <- args[2]; nat_f <- args[3]; old_f <- args[4]; score_f <- args[5]; fig_dir <- args[6]; out_dir <- args[7]
source("src/final/check_helpers.R")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
chk <- data.frame(check = character(0), result = character(0), detail = character(0), stringsAsFactors = FALSE)
rec <- function(check, cond, detail = "") {
  r <- if (is.na(cond)) "SKIPPED" else if (isTRUE(cond)) "PASS" else "FAIL"
  chk[nrow(chk) + 1, ] <<- list(check, r, detail); cat(sprintf("[%s] %s  %s\n", r, check, detail))
}
METHODS <- c("gpls_svd", "gpls_qr", "gpls_irlba", "aggpca"); SIZES <- c(500, 1000, 2000, 4000)
LABEL <- c(gpls_svd = "guided-PLS (full SVD)", gpls_qr = "guided-PLS (thin QR, default)",
           gpls_irlba = "guided-PLS (truncated SVD)", aggpca = "Aggregated PCA")
ENV <- c("guidedPLS", "R", "BLAS", "omp_threads", "openblas_threads", "host")

r <- read.delim(runs_f, stringsAsFactors = FALSE)
p <- check_cost_runs(r, METHODS, SIZES, 3, ENV)
rec("計測表は 4 手法 x 4 サイズ x 3 回 = 48 行で、欠落・重複なし、実行環境は 1 種類", nrow(p) == 0 && nrow(r) == 48,
    sprintf("%d 行, 問題 %d 件; %s", nrow(r), nrow(p), paste(sprintf("%s=%s", setdiff(ENV, "host"), sapply(r[1, setdiff(ENV, "host")], as.character)), collapse = ", ")))
rec("guidedPLS 1.3.1、BLAS 1 スレッド", all(r$guidedPLS == "1.3.1") && all(r$openblas_threads == 1))
rec("条件は N = 500 + 500、K = 5、k = 4、p2 = 0.8 x p1", all(r$n1 == 500 & r$n2 == 500 & r$K == 5 & r$k == 4 & r$p2 == 0.8 * r$p1))
cpu <- r$cpu_sec / r$time_sec
rec("CPU 時間 / 経過時間が 1 に近い (1 スレッドで動いた)", all(cpu > 0.9 & cpu < 1.1), sprintf("%.3f - %.3f", min(cpu), max(cpu)))

# 参考計測 (conda 環境の R) と旧計測 (v1.2.1) が混ざっていないこと
if (file.exists(nat_f)) {
  nat <- read.delim(nat_f, stringsAsFactors = FALSE)
  rec("参考計測 (native) は別の環境で、正式な表と行を共有しない", !any(unique(nat$R) %in% unique(r$R)) &&
        !any(paste(nat$method, nat$p1, nat$rep, nat$time_sec, nat$rss_peak_mb) %in% paste(r$method, r$p1, r$rep, r$time_sec, r$rss_peak_mb)),
      sprintf("正式 R %s / 参考 R %s", unique(r$R), paste(unique(nat$R), collapse = ",")))
} else rec("参考計測 (native) は別の環境で、正式な表と行を共有しない", NA, "参考計測の表がない")

# ---- 丸める前の値から集計 ----------------------------------------------------
agg <- do.call(rbind, lapply(METHODS, function(m) do.call(rbind, lapply(SIZES, function(s) {
  x <- r[r$method == m & r$p1 == s, ]
  data.frame(method = m, label = LABEL[[m]], p1 = s, p2 = x$p2[1], total_features = s + x$p2[1], n_runs = nrow(x),
             time_mean_sec = mean(x$time_sec), time_sd_sec = sd(x$time_sec), time_min_sec = min(x$time_sec), time_max_sec = max(x$time_sec),
             rss_peak_mean_mb = mean(x$rss_peak_mb), rss_peak_sd_mb = sd(x$rss_peak_mb), rss_before_fit_mean_mb = mean(x$rss_before_mb),
             r_heap_peak_mean_mb = mean(x$r_heap_peak_mb), stringsAsFactors = FALSE)
}))))
s <- read.delim(sum_f, stringsAsFactors = FALSE)
mm <- merge(agg, s, by = c("method", "p1"))
gap_t <- max(abs(mm$time_mean_sec - mm$time_mean) / mm$time_mean); gap_r <- max(abs(mm$rss_peak_mean_mb - mm$rss_peak_mb_mean) / mm$rss_peak_mb_mean)
gap_sd <- max(abs(mm$time_sd_sec - mm$time_sd))
rec("図の入力 (cost_summary.tsv) は 16 行で、1 回ごとの値から計算した平均・SD と一致",
    nrow(s) == 16 && nrow(mm) == 16 && gap_t < 1e-12 && gap_r < 1e-12 && gap_sd < 1e-12 && all(mm$n == 3),
    sprintf("相対差の最大: 時間 %.1e, RSS %.1e; SD の差 %.1e", gap_t, gap_r, gap_sd))
rec("図の入力は guidedPLS 1.3.1 の計測だけ", all(s$package == "guidedPLS 1.3.1") && setequal(unique(s$method), METHODS), paste(unique(s$package), collapse = ","))
if (file.exists(old_f)) {
  o <- read.delim(old_f, stringsAsFactors = FALSE)
  oo <- merge(o, s, by = c("method", "p1"))   # 手法名が同じ行 (irlba, aggpca) で値が違うこと
  rec("旧計測 (v1.2.1) は別の表で、図の入力と値が重ならない", !any(oo$time_mean.x == oo$time_mean.y) && !("gpls_qr" %in% o$method),
      sprintf("旧表の手法: %s", paste(unique(o$method), collapse = ",")))
}

# ---- full SVD と thin QR の比 (同じ版・同じ条件の fit 時間) ---------------------
tr <- time_ratio(r, "gpls_svd", "gpls_qr")
w <- function(m, col) agg[[col]][match(paste(m, SIZES), paste(agg$method, agg$p1))]
ratio <- data.frame(p1 = SIZES, p2 = 0.8 * SIZES, total_features = 1.8 * SIZES,
                    svd_time_mean_sec = w("gpls_svd", "time_mean_sec"), qr_time_mean_sec = w("gpls_qr", "time_mean_sec"),
                    time_ratio_svd_over_qr = as.numeric(tr[as.character(SIZES)]),
                    svd_rss_peak_mean_mb = w("gpls_svd", "rss_peak_mean_mb"), qr_rss_peak_mean_mb = w("gpls_qr", "rss_peak_mean_mb"))
ratio$rss_change_percent <- 100 * (ratio$qr_rss_peak_mean_mb / ratio$svd_rss_peak_mean_mb - 1)
ratio$basis <- "fit only; guidedPLS 1.3.1, same input, same container, 1 thread, 3 runs each"
rec("時間比は平均どうしの比 (丸める前)", all(abs(ratio$time_ratio_svd_over_qr - ratio$svd_time_mean_sec / ratio$qr_time_mean_sec) < 1e-12),
    paste(sprintf("%.2f", ratio$time_ratio_svd_over_qr), collapse = " / "))

# 照合用の概数 (依頼文)。出力の表には使わない。書かれた桁に丸めて比べる (境目を含む)。
big <- agg[agg$p1 == 4000, ]; v <- function(m, col) big[[col]][big$method == m]
ref <- list(c(v("gpls_svd", "time_mean_sec"), 23.83, 0.005), c(v("gpls_qr", "time_mean_sec"), 0.364, 0.0005),
            c(v("gpls_irlba", "time_mean_sec"), 1.09, 0.005), c(v("aggpca", "time_mean_sec"), 0.035, 0.0005),
            c(v("gpls_svd", "rss_peak_mean_mb"), 642, 0.5), c(v("gpls_qr", "rss_peak_mean_mb"), 279, 0.5),
            c(ratio$time_ratio_svd_over_qr[ratio$p1 == 4000], 65.5, 0.05))
rec("7,200 特徴量の値が照合用の概数と一致 (時間 4 手法、ピーク RSS 2 手法、時間比)",
    all(sapply(ref, function(x) abs(x[1] - x[2]) <= x[3] + 1e-9)), paste(sapply(ref, function(x) format(x[1], digits = 6)), collapse = " / "))

# 時間を測った fit のスコアが solver 間で一致していること (migration の記録)
if (file.exists(score_f)) {
  sc <- read.delim(score_f, stringsAsFactors = FALSE)
  rec("計測した fit のスコアは full SVD と一致 (thin QR、irlba; 許容超過 0)", sum(sc$n_exceed) == 0 && setequal(unique(sc$method), c("gpls_qr", "gpls_irlba")),
      sprintf("%d 比較, 最大の差 %.1e", nrow(sc), max(sc$maxabs_s1, sc$maxabs_s2)))
}

# ---- 図の文字 ------------------------------------------------------------------
pdf_f <- file.path(fig_dir, "FigR4_cost.pdf")
if (file.exists(pdf_f) && nzchar(Sys.which("pdftotext"))) {
  raw <- paste(system2("pdftotext", c(pdf_f, "-"), stdout = TRUE), collapse = " ")
  # R の pdf() はハイフンをマイナス記号 (U+2212) として書き出す。照合ではハイフンに戻す。
  txt <- gsub("\u2212", "-", raw)
  chk[nrow(chk) + 1, ] <- list("図 (PDF) の凡例のハイフン", "NOTE",
                               if (grepl("guided\u2212PLS", raw)) "PDF では guided-PLS のハイフンがマイナス記号 (U+2212) として出力されている (PNG は通常のハイフン)" else "通常のハイフン")
  fonts <- system2("pdffonts", pdf_f, stdout = TRUE)
  chk[nrow(chk) + 1, ] <- list("図 (PDF) のフォント埋め込み", "NOTE",
                               if (any(grepl("\\bno +no +no\\b|Type 1 +Custom +no", fonts))) "Helvetica は埋め込まれていない (R の pdf() の既定)" else "埋め込み済み")
  need <- c(LABEL, "Fit time (s, 1 thread)", "Peak memory (RSS, MB)", "Total number of features (p1 + p2)", "900", "1800", "3600", "7200")
  rec("図 (PDF) に 4 系列の凡例、軸ラベルと単位、4 サイズの目盛りがある", all(sapply(need, grepl, x = txt, fixed = TRUE)),
      paste(need[!sapply(need, grepl, x = txt, fixed = TRUE)], collapse = "; "))
  rec("図 (PDF) に旧版の系列名 (guided-CCA、旧既定の表記) がない", !grepl("guided-CCA", txt, fixed = TRUE) && !grepl("full SVD, default", txt, fixed = TRUE))
} else rec("図 (PDF) に 4 系列の凡例、軸ラベルと単位、4 サイズの目盛りがある", NA, "PDF または pdftotext がない")

nm <- sapply(agg, is.numeric) & !names(agg) %in% c("p1", "p2", "total_features", "n_runs")
for (n in names(agg)[nm]) agg[[n]] <- num(agg[[n]])
for (n in setdiff(names(ratio)[sapply(ratio, is.numeric)], c("p1", "p2", "total_features"))) ratio[[n]] <- num(ratio[[n]])
write_tsv(agg, file.path(out_dir, "cost_figure_values.tsv")); write_tsv(ratio, file.path(out_dir, "cost_svd_vs_qr.tsv"))
write_tsv(chk, file.path(out_dir, "cost_checks.tsv"))
cat(sprintf("\nCost figure: %d checks, %d failed, %d skipped\n", nrow(chk), sum(chk$result == "FAIL"), sum(chk$result == "SKIPPED")))
if (any(chk$result == "FAIL")) quit(status = 1)
