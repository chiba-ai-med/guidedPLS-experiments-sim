# =============================================================================
# guidedPLS v1.3.1 で置き換える手法だけを 1 データセットに対して実行する
#
#   gpls      : guidedPLS::guidedPLS(X1, X2, Y1, Y2, k, solver = "qr",
#                                    sumcor = FALSE, cortest = FALSE)
#   aggpca    : guidedPLS::aggrPCA(X1, X2, Y1, Y2, k, proj = "unit")
#   aggpca_ls : guidedPLS::aggrPCA(X1, X2, Y1, Y2, k, proj = "ls")
#
# run_methods.R (v1.2.1) との違い:
#   - 潜在次元数は掲載用の規則 k = min(k_max, K_meta - 1) を直接指定する。
#     run_methods.R はまず K 成分で fit していたが、aggrPCA は数値ランク (K - 1)
#     を超える k で停止する。LS 射影は指定した k で作られる。
#   - 旧規則 k_rule = "K"、全特異値のランク解析、成分ごとの診断は計算しない
#     (旧結果を再利用する)。guidedPLS(solver = "qr") の res$d は先頭 k 個だけで、
#     ランクの推定には使えない。
#   - 入力 Y は未中心化の one-hot (run_methods.R と同じ one_hot())。
#   - 入力データ sim.rds は run_methods.R と同じファイルを読む (再生成しない)。
# 依存は base R と guidedPLS だけ (コンテナ ghcr.io/rikenbit/guidedpls でも動く)。
# =============================================================================
# Usage: Rscript src/revision/run_methods_v131.R <sim.rds> <k_max> <methods,csv> \
#   <rlib> <version> <sha> <solver> <out_scores.rds> <out_fit_stats.tsv> <out_spectrum.tsv>
# =============================================================================

args   <- commandArgs(trailingOnly = TRUE)
sim_f  <- args[1]; k_max <- as.integer(args[2]); methods <- strsplit(args[3], ",")[[1]]
rlib   <- args[4]; version <- args[5]; sha <- args[6]; solver <- args[7]
out_sc <- args[8]; out_fit <- args[9]; out_spec <- args[10]

this_dir <- dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)))
source(file.path(this_dir, "common.R"))
source(file.path(this_dir, "..", "v131", "use_v131.R"))
pk <- use_guidedpls_v131(rlib, version, sha)
stopifnot(all(methods %in% c("gpls", "aggpca", "aggpca_ls")))

sim <- readRDS(sim_f)
X1 <- sim$X1; X2 <- sim$X2
id <- sim$params[c("exp", "scenario", "noise", "seed")]
cat(sprintf("=== run_methods_v131 (%s / %s noise=%s seed=%s) ===\n",
            id$exp, id$scenario, id$noise, id$seed))
cat(paste(names(runtime_info()), runtime_info(), sep = "=", collapse = "  "), "\n")

fit_v131 <- function(m, X1, X2, Y1, Y2, k) {
  if (m == "gpls") {
    o <- guidedPLS::guidedPLS(X1, X2, Y1, Y2, k = k, solver = solver,
                              sumcor = FALSE, cortest = FALSE)
    list(s1 = o$scoreX1, s2 = o$scoreX2, d = o$res$d, d_full = FALSE, rank = NA_integer_,
         n_used = ncol(Y1), n_excl = 0L)
  } else {
    o <- guidedPLS::aggrPCA(X1, X2, Y1, Y2, k = k,
                            proj = if (m == "aggpca") "unit" else "ls")
    list(s1 = o$scoreX1, s2 = o$scoreX2, d = o$d, d_full = TRUE, rank = o$rank,
         n_used = sum(o$categories$used), n_excl = sum(!o$categories$used))
  }
}
timed_fit <- function(expr_fun) {          # run_methods.R と同じ計測
  g0 <- gc(reset = TRUE); base_mb <- sum(g0[, 2])
  err <- NA_character_; wrn <- character(0); fit <- NULL
  tm <- system.time(fit <- withCallingHandlers(
    tryCatch(expr_fun(), error = function(e) { err <<- conditionMessage(e); NULL }),
    warning = function(w) { wrn <<- c(wrn, conditionMessage(w)); invokeRestart("muffleWarning") }
  ))[["elapsed"]]
  g1 <- gc(); peak_mb <- sum(g1[, 6])
  list(fit = fit, time = tm, base_mb = base_mb, peak_mb = peak_mb, err = err, wrn = wrn)
}

scores <- list(); fit_rows <- list(); spec_rows <- list()
for (variant in names(sim$meta)) {
  mv <- sim$meta[[variant]]; K <- mv$K
  Y1 <- one_hot(mv$m1, K); Y2 <- one_hot(mv$m2, K)
  k <- min(k_max, K - 1)
  # 入力 Y の確認: 未中心化の 0/1、行和 1、カテゴリ名と順序が両側で同じ
  stopifnot(all(Y1 %in% c(0, 1)), all(Y2 %in% c(0, 1)), all(rowSums(Y1) == 1),
            all(rowSums(Y2) == 1), identical(colnames(Y1), colnames(Y2)))
  n1 <- colSums(Y1); n2 <- colSums(Y2)
  cat(sprintf("[%s] K=%d k=%d  class sizes X1={%s} X2={%s}\n", variant, K, k,
              paste(n1, collapse = ","), paste(n2, collapse = ",")))
  scores[[variant]] <- list()
  for (m in methods) {
    r <- timed_fit(function() fit_v131(m, X1, X2, Y1, Y2, k))
    st <- if (!is.na(r$err)) paste("error:", r$err) else "ok"
    f <- r$fit
    if (!is.null(f)) {
      stopifnot(nrow(f$s1) == nrow(X1), nrow(f$s2) == nrow(X2), ncol(f$s1) == k, ncol(f$s2) == k)
      if (!all(is.finite(f$s1)) || !all(is.finite(f$s2))) st <- "error: non-finite scores"
      if (f$n_excl > 0 || f$n_used != K) st <- "error: categories were excluded"
      scores[[variant]][[m]] <- list(Km1 = list(s1 = unname(as.matrix(f$s1)),
                                                s2 = unname(as.matrix(f$s2))))
      d <- as.numeric(f$d)
      spec_rows[[length(spec_rows) + 1]] <- data.frame(
        exp = id$exp, scenario = id$scenario, noise = id$noise, seed = id$seed,
        variant = variant, K_meta = K, method = m, comp = seq_along(d), d = d,
        d_is_full_spectrum = f$d_full, package_rank = f$rank, stringsAsFactors = FALSE)
    }
    fit_rows[[length(fit_rows) + 1]] <- data.frame(
      exp = id$exp, scenario = id$scenario, noise = id$noise, seed = id$seed,
      variant = variant, K_meta = K, method = m, k_fit = k,
      time_sec = r$time, r_heap_base_mb = r$base_mb, r_heap_peak_mb = r$peak_mb,
      status = st, replica_maxdiff = NA_real_,
      n_empty_x1 = sum(n1 == 0), n_empty_x2 = sum(n2 == 0),
      n_cat_used = if (is.null(f)) NA else f$n_used,
      n_warnings = length(r$wrn), warnings = paste(unique(r$wrn), collapse = " | "),
      guidedPLS = pk$version, stringsAsFactors = FALSE)
  }
}

dir.create(dirname(out_sc), recursive = TRUE, showWarnings = FALSE)
saveRDS(scores, out_sc)
fit_df <- do.call(rbind, fit_rows)
write_tsv(fit_df, out_fit); write_tsv(do.call(rbind, spec_rows), out_spec)
print(aggregate(time_sec ~ method, fit_df, mean))
bad <- fit_df[fit_df$status != "ok" | fit_df$n_warnings > 0, c("variant", "method", "status", "warnings")]
if (nrow(bad)) { cat("--- failed fits / warnings ---\n"); print(bad) }
cat("Done.\n")
