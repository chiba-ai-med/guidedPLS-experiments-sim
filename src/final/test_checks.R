# =============================================================================
# check_helpers.R のテスト。答えの分かっている小さなデータを使い、誤った処理なら
# 落ちることを確かめる。1 つでも失敗すれば終了コード 1。
# Usage: Rscript src/final/test_checks.R [out.tsv]
# =============================================================================
args <- commandArgs(trailingOnly = TRUE)
source("src/final/check_helpers.R")
res <- data.frame(test = character(0), passed = logical(0), detail = character(0), stringsAsFactors = FALSE)
ok <- function(name, cond, detail = "") {
  res[nrow(res) + 1, ] <<- list(name, isTRUE(cond), detail)
  cat(sprintf("[%s] %s %s\n", if (isTRUE(cond)) "PASS" else "FAIL", name, detail))
}
near <- function(a, b, tol = 1e-12) all(abs(a - b) <= tol)

# ---- 表の検査 ---------------------------------------------------------------
ex <- list(noise_level = c(0.2, 0.8), seed = 1:3, condition = c("a", "b"), metric = "m")
g <- expand.grid(ex, stringsAsFactors = FALSE); g$value <- seq_len(nrow(g)) / 10
ok("T01 完全な表は問題なし", nrow(check_design(g, ex)) == 0)
dup <- g[g$noise_level == 0.8 & g$seed == 1 & g$condition == "a", ]
p <- check_design(rbind(g, dup), ex)
ok("T02 重複行を検出", identical(p$problem, "duplicate_key") && p$detail == "0.8 | 1 | a | m", p$detail[1])
p <- check_design(g[!(g$seed == 2 & g$noise_level == 0.8 & g$condition == "b"), ], ex)
ok("T03 seed の欠落を検出", identical(p$problem, "missing_key") && p$detail == "0.8 | 2 | b | m", p$detail[1])
g2 <- g; g2$value[3] <- NA
ok("T04 欠損値を検出", identical(check_design(g2, ex)$problem, "nonfinite_value"))
g3 <- g; g3$seed[g3$seed == 3] <- 4
ok("T05 想定外の seed を検出 (欠落と余分の両方)", setequal(unique(check_design(g3, ex)$problem), c("missing_key", "unexpected_key")))
# 重複で行数だけ合っている場合 (1 行欠落 + 1 行重複) も見逃さない
g4 <- g; g4[2, ] <- g4[1, ]
ok("T06 行数が合っていても重複と欠落を検出", setequal(check_design(g4, ex)$problem, c("duplicate_key", "missing_key")))

# ---- 平均と標本 SD ----------------------------------------------------------
d <- data.frame(condition = "a", noise_level = rep(c(0.2, 0.8), each = 2), value = c(1, 2, 3, 4))
m <- mean_sd(d, "condition")
ok("T07 平均 2.5、標本 SD sqrt(5/3)", m$n == 4 && near(m$mean, 2.5) && near(m$sd, sqrt(5 / 3)), sprintf("sd=%.6f", m$sd))
ok("T08 母 SD (n で割る) とは一致しない", !near(m$sd, sqrt(5 / 4), 1e-6))
m2 <- mean_sd(d, c("condition", "noise_level"))
ok("T09 ノイズ水準別は n=2、SD は sqrt(0.5)", all(m2$n == 2) && near(m2$mean, c(1.5, 3.5)) && near(m2$sd, sqrt(0.5)))
ok("T10 全水準をまとめた SD は水準別の SD と違う", !near(m$sd, m2$sd[1], 1e-6))
ci_half <- qt(0.975, m$n - 1) * m$sd / sqrt(m$n)
ok("T11 SD と 95% 信頼区間の半幅は別の量", !near(ci_half, m$sd, 1e-3), sprintf("sd=%.3f, CI half=%.3f", m$sd, ci_half))
ok("T12 R の mean / sd と一致", near(m$mean, mean(d$value)) && near(m$sd, sd(d$value)))

# ---- kNN 精度の平均 ---------------------------------------------------------
k <- data.frame(seed = c(1, 1, 1), metric = c("knn_acc_1to2", "knn_acc_2to1", "knn_acc_mean"), value = c(0.8, 0.6, 0.7))
ok("T13 2 方向の平均と一致すれば差 0", near(knn_mean_gap(k, "seed"), 0))
k$value[3] <- 0.8
ok("T14 片方向の値が入っていれば差が出る", near(knn_mean_gap(k, "seed"), 0.1))

# ---- 重心距離 (表示する 2 成分だけ) ------------------------------------------
s1 <- rbind(c(0, 0, 0, 0), c(0, 0, 0, 0), c(10, 10, 0, 0), c(10, 10, 0, 0))
s2 <- rbind(c(3, 4, 100, 0), c(3, 4, 100, 0), c(10, 10, 0, 7), c(10, 10, 0, 7))
z <- c(1, 1, 2, 2)
ok("T15 2 成分の重心距離は 5 と 0", near(centroid_distance(s1, s2, z, z, 1:2), c(5, 0)))
ok("T16 4 成分では別の値 (sqrt(10025), 7)", near(centroid_distance(s1, s2, z, z, 1:4), c(sqrt(10025), 7)))
sg <- c(-1, 1, 1, 1)
ok("T17 X1 と X2 に共通の符号反転では距離は不変",
   near(centroid_distance(sweep(s1, 2, sg, "*"), sweep(s2, 2, sg, "*"), z, z, 1:2), c(5, 0)))

# ---- kNN (総当たり) ---------------------------------------------------------
src <- rbind(c(0, 0), c(0, 1), c(1, 0), c(10, 10), c(10, 11), c(11, 10))
tgt <- rbind(c(0.2, 0.2), c(10.2, 10.2), c(9, 9), c(0.5, 0.5))
ok("T18 kNN 転移精度 0.75 (4 点中 3 点正解)", near(knn_transfer_bruteforce(src, tgt, c(1, 1, 1, 2, 2, 2), c(1, 2, 1, 1), 3), 0.75))

# ---- 計算コストの表 ---------------------------------------------------------
mk <- function() {
  r <- expand.grid(method = c("gpls_svd", "gpls_qr"), p1 = c(500, 4000), rep = 1:3, stringsAsFactors = FALSE)
  r$time_sec <- ifelse(r$method == "gpls_svd", ifelse(r$p1 == 4000, c(23.6, 23.8, 24.1)[r$rep], 0.075),
                       ifelse(r$p1 == 4000, c(0.362, 0.364, 0.366)[r$rep], 0.04))
  r$rss_peak_mb <- 200; r$R <- "4.7.0"; r$guidedPLS <- "1.3.1"; r
}
r <- mk(); cc <- function(x) check_cost_runs(x, c("gpls_svd", "gpls_qr"), c(500, 4000), 3, c("R", "guidedPLS"))
ok("T19 正しい計測表は問題なし", nrow(cc(r)) == 0)
ok("T20 反復が 2 回しかないセルを検出", "wrong_number_of_runs" %in% cc(r[-1, ])$problem)
r2 <- r; r2$R[r2$method == "gpls_qr" & r2$p1 == 4000] <- "4.5.1"
ok("T21 別の環境の計測が混ざっていれば検出", "mixed_environment" %in% cc(r2)$problem)
ok("T22 重複した計測行を検出", "duplicate_run" %in% cc(rbind(r, r[1, ]))$problem)
ok("T23 手法の欠落を検出", "missing_cell" %in% cc(r[r$method != "gpls_qr", ])$problem)
ratio <- time_ratio(r, "gpls_svd", "gpls_qr")
exact <- mean(c(23.6, 23.8, 24.1)) / mean(c(0.362, 0.364, 0.366))
ok("T24 時間比は丸める前の平均から", near(ratio[["4000"]], exact), sprintf("%.4f", ratio[["4000"]]))
ok("T25 丸めた値どうしの比とは一致しない", !near(ratio[["4000"]], round(mean(c(23.6, 23.8, 24.1))) / round(mean(c(0.362, 0.364, 0.366)), 2), 1e-3))
ok("T26 反復ごとの比の平均とも区別する", !near(ratio[["4000"]], mean(c(23.6, 23.8, 24.1) / c(0.362, 0.364, 0.366)), 1e-6))

cat(sprintf("\n%d tests, %d failed\n", nrow(res), sum(!res$passed)))
if (length(args) >= 1) write_tsv(res, args[1])
if (any(!res$passed)) quit(status = 1)
