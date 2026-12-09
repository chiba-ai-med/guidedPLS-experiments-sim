# =============================================================================
# 1 データセットに対して、全 metadata variant × 全手法を実行する
#   (同一プロセス・同一入力で全手法を走らせ、手法間で入力が揃うことを保証)
#
# 潜在次元数 (評価ラベルは使わない):
#   k_fit            = min(k_max, K_meta)        … パッケージが許す最大 (既存規則)
#   k_rule "K"       : k = min(k_max, K_meta)    … 既存 Figure 2 の規則
#   k_rule "Km1"     : k = min(k_max, K_meta−1)  … カテゴリ中心化後のランク上限
# =============================================================================
# Usage: Rscript src/revision/run_methods.R \
#   <sim.rds> <config.yaml> <exp> <out_scores.rds> <out_fit_stats.tsv> <out_spectrum.tsv>
# =============================================================================

args   <- commandArgs(trailingOnly = TRUE)
sim_f  <- args[1]; cfg_f <- args[2]; exp_name <- args[3]
out_sc <- args[4]; out_fit <- args[5]; out_spec <- args[6]

this_dir <- dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)))
source(file.path(this_dir, "common.R")); source(file.path(this_dir, "methods.R"))

cfg <- yaml::read_yaml(cfg_f)
use_revision_lib(cfg$rlib)
suppressPackageStartupMessages(library(guidedPLS))
ex      <- cfg$experiments[[exp_name]]
methods <- unlist(ex$methods)
k_max   <- as.integer(ex$k_max)
lam     <- as.numeric(cfg$cca_lambda)

sim <- readRDS(sim_f)
X1 <- sim$X1; X2 <- sim$X2
id <- sim$params[c("exp", "scenario", "noise", "seed")]
cat(sprintf("=== run_methods (%s / %s noise=%s seed=%s) guidedPLS %s ===\n",
            id$exp, id$scenario, id$noise, id$seed, packageVersion("guidedPLS")))

timed_fit <- function(expr_fun) {
  g0 <- gc(reset = TRUE); base_mb <- sum(g0[, 2])
  err <- NA_character_; fit <- NULL
  tm <- system.time(fit <- tryCatch(expr_fun(), error = function(e) {
    err <<- conditionMessage(e); NULL }))[["elapsed"]]
  g1 <- gc(); peak_mb <- sum(g1[, 6])
  list(fit = fit, time = tm, base_mb = base_mb, peak_mb = peak_mb, err = err)
}

scores <- list(); fit_rows <- list(); spec_rows <- list()
add_fit_row <- function(variant, method, K, k_fit, r, extra = NA_real_) {
  fit_rows[[length(fit_rows) + 1]] <<- data.frame(
    exp = id$exp, scenario = id$scenario, noise = id$noise, seed = id$seed,
    variant = variant, K_meta = K, method = method, k_fit = k_fit,
    time_sec = r$time, r_heap_base_mb = r$base_mb, r_heap_peak_mb = r$peak_mb,
    status = ifelse(is.na(r$err), "ok", paste("error:", r$err)),
    replica_maxdiff = extra, stringsAsFactors = FALSE)
}
add_spec <- function(variant, method, K, d) {
  d <- as.numeric(d); rs <- rank_stats(d)
  keep <- seq_len(min(length(d), K + 2))
  spec_rows[[length(spec_rows) + 1]] <<- data.frame(
    exp = id$exp, scenario = id$scenario, noise = id$noise, seed = id$seed,
    variant = variant, K_meta = K, method = method, comp = keep, d = d[keep],
    rank_bound = K - 1, numerical_rank = rs[["numerical_rank"]],
    entropy_rank = rs[["entropy_rank"]],
    participation_ratio = rs[["participation_ratio"]], stringsAsFactors = FALSE)
}

for (variant in names(sim$meta)) {
  mv <- sim$meta[[variant]]; K <- mv$K
  Y1 <- one_hot(mv$m1, K); Y2 <- one_hot(mv$m2, K)
  k_fit <- min(k_max, K); k_km1 <- min(k_max, K - 1)
  cat(sprintf("[%s] K=%d k_fit=%d k_Km1=%d  class sizes X1={%s} X2={%s}\n",
              variant, K, k_fit, k_km1,
              paste(colSums(Y1), collapse = ","), paste(colSums(Y2), collapse = ",")))
  scores[[variant]] <- list()
  for (m in methods) {
    r <- timed_fit(function() fit_method(m, X1, X2, Y1, Y2, k_fit, lam))
    extra <- NA_real_
    if (!is.null(r$fit)) {
      f <- r$fit
      stopifnot(nrow(f$s1) == nrow(X1), nrow(f$s2) == nrow(X2),
                ncol(f$s1) == k_fit, ncol(f$s2) == k_fit)
      scores[[variant]][[m]] <- list(K = f$trunc(k_fit), Km1 = f$trunc(k_km1))
      if (m == "gpls") {
        # レプリカ (norm = none) がパッケージと一致することを毎回確認し、
        # 全特異値スペクトルはレプリカから取得する
        rp <- fit_gpls_core(X1, X2, Y1, Y2, k_fit, "none")
        j  <- seq_len(k_km1)
        extra <- max(abs(abs(rp$s1[, j]) - abs(f$s1[, j])),
                     abs(abs(rp$s2[, j]) - abs(f$s2[, j])))
        add_spec(variant, m, K, rp$d)
      } else {
        add_spec(variant, m, K, f$d)
      }
    }
    add_fit_row(variant, m, K, k_fit, r, extra)
  }
}

# paired 参照 (metadata を使わない。paired データがあるときのみ)
if (!is.null(sim$paired) && isTRUE(ex$pls_paired)) {
  r <- timed_fit(function() fit_pls_paired(sim$paired$X1, sim$paired$X2, k_max))
  # 潜在次元数は他の手法と同じ規則 (K = 正しい metadata のカテゴリ数)。
  # Km1 は Figure 2 (config.yaml の guidedpls_r = K - 1) と同じ成分数になる。
  K_ref <- sim$meta[["correct"]]$K
  scores[["paired"]] <- list(pls_paired = list(K = r$fit$trunc(min(k_max, K_ref)),
                                               Km1 = r$fit$trunc(min(k_max, K_ref - 1))))
  add_fit_row("paired", "pls_paired", NA, k_max, r)
}

dir.create(dirname(out_sc), recursive = TRUE, showWarnings = FALSE)
saveRDS(scores, out_sc)
fit_df <- do.call(rbind, fit_rows)
write_tsv(fit_df, out_fit); write_tsv(do.call(rbind, spec_rows), out_spec)
print(aggregate(time_sec ~ method, fit_df, mean))
bad <- fit_df[fit_df$status != "ok", c("variant", "method", "status")]
if (nrow(bad)) { cat("--- failed fits ---\n"); print(bad) }
cat(sprintf("max replica diff vs package: %.3g\n",
            max(fit_df$replica_maxdiff, na.rm = TRUE)))
cat("Done.\n")
