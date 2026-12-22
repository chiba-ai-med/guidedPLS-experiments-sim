# =============================================================================
# 最終確認 (2026-12) 用の小さな関数。base R のみ。作図コード (src/plot_figure2.R,
# src/revision/plot_revision.R) とは独立に書いてあり、それらを読み込まない。
# =============================================================================

# 表が「キーの全組み合わせを 1 行ずつ持つ」ことの検査。
#   d        : data.frame
#   expected : list(列名 = 期待する水準)。全組み合わせが 1 回ずつ現れるはず
#   value    : 値の列 (有限であること)
# 戻り値: 問題の一覧 (0 行なら問題なし)
check_design <- function(d, expected, value = "value") {
  keys <- names(expected)
  out <- data.frame(problem = character(0), detail = character(0), stringsAsFactors = FALSE)
  add <- function(p, x) if (length(x)) out <<- rbind(out, data.frame(problem = p, detail = x, stringsAsFactors = FALSE))
  miss_col <- setdiff(c(keys, value), names(d))
  if (length(miss_col)) { add("missing_column", miss_col); return(out) }
  key_of <- function(x) do.call(paste, c(lapply(x[keys], as.character), sep = " | "))
  k <- key_of(d)
  add("duplicate_key", unique(k[duplicated(k)]))
  grid <- expand.grid(lapply(expected, as.character), stringsAsFactors = FALSE)
  add("missing_key", setdiff(key_of(grid), k))
  add("unexpected_key", setdiff(unique(k), key_of(grid)))
  add("nonfinite_value", k[!is.finite(d[[value]])])
  out
}

# 平均と標本標準偏差 (n - 1 で割る)。丸めない。
mean_sd <- function(d, by, value = "value") {
  g <- interaction(d[by], drop = TRUE, lex.order = TRUE)
  res <- do.call(rbind, lapply(split(seq_len(nrow(d)), g), function(i) {
    v <- d[[value]][i]; n <- length(v); m <- sum(v) / n
    cbind(d[i[1], by, drop = FALSE],
          data.frame(n = n, mean = m, sd = if (n > 1) sqrt(sum((v - m)^2) / (n - 1)) else NA_real_))
  }))
  rownames(res) <- NULL
  res
}

# 2 方向の kNN 精度の平均が表の knn_acc_mean と合うか (最大の差を返す)
knn_mean_gap <- function(d, keys) {
  w <- reshape(d[d$metric %in% c("knn_acc_1to2", "knn_acc_2to1", "knn_acc_mean"), c(keys, "metric", "value")],
               idvar = keys, timevar = "metric", direction = "wide")
  max(abs((w$value.knn_acc_1to2 + w$value.knn_acc_2to1) / 2 - w$value.knn_acc_mean))
}

# クラス重心間の距離 (X1 と X2 の重心、指定した成分だけ)。クラスごとの距離を返す。
centroid_distance <- function(s1, s2, z1, z2, comps) {
  cls <- sort(unique(c(z1, z2)))
  sapply(cls, function(k) {
    a <- colMeans(s1[z1 == k, comps, drop = FALSE]); b <- colMeans(s2[z2 == k, comps, drop = FALSE])
    sqrt(sum((a - b)^2))
  })
}

# kNN によるラベル転移 (総当たりの距離。評価コードの RANN とは別実装)。
# 多数決の同数は、ラベルを文字列として並べたときの先頭 (評価コードと同じ規則)。
knn_transfer_bruteforce <- function(src, tgt, src_lbl, tgt_lbl, k) {
  d2 <- outer(rowSums(tgt^2), rowSums(src^2), "+") - 2 * tgt %*% t(src)
  pred <- apply(d2, 1, function(r) {
    tab <- table(as.character(src_lbl[order(r)[seq_len(k)]])); names(tab)[which.max(tab)]
  })
  mean(pred == as.character(tgt_lbl))
}

# 計算コストの計測表の検査。1 行 = 1 プロセス。
#   期待: methods × sizes の各セルに reps 回、環境の列 (env_cols) は全行で同じ値
check_cost_runs <- function(runs, methods, sizes, reps, env_cols) {
  out <- data.frame(problem = character(0), detail = character(0), stringsAsFactors = FALSE)
  add <- function(p, x) if (length(x)) out <<- rbind(out, data.frame(problem = p, detail = x, stringsAsFactors = FALSE))
  cell <- paste(runs$method, runs$p1)
  want <- as.vector(outer(methods, sizes, paste))
  add("missing_cell", setdiff(want, cell)); add("unexpected_cell", setdiff(unique(cell), want))
  n <- table(cell); add("wrong_number_of_runs", sprintf("%s: %d", names(n)[n != reps], n[n != reps]))
  rk <- paste(cell, runs$rep); add("duplicate_run", unique(rk[duplicated(rk)]))
  for (e in env_cols) {
    u <- unique(as.character(runs[[e]]))
    if (length(u) != 1) add("mixed_environment", sprintf("%s: %s", e, paste(u, collapse = ", ")))
  }
  add("nonfinite", cell[!is.finite(runs$time_sec) | !is.finite(runs$rss_peak_mb)])
  out
}

# 手法 a と b の平均時間の比 (丸める前の平均から)
time_ratio <- function(runs, a, b) {
  m <- tapply(runs$time_sec, list(runs$p1, runs$method), mean)
  m[, a] / m[, b]
}

# 空欄は "-" と書く (行末に空白を残さない)
write_tsv <- function(d, f) {
  for (n in names(d)) if (is.character(d[[n]])) d[[n]][!is.na(d[[n]]) & d[[n]] == ""] <- "-"
  write.table(d, f, sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
}
num <- function(x) format(x, digits = 15, trim = TRUE)   # 表には丸めない値を書く
