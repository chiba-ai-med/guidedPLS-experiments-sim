# =============================================================================
# Figure 2: 潜在次元数 k = 5 (改訂前) と k = 4 (改訂後) の評価指標の比較
#   k-means の seed 固定の影響と、k の変更の影響を分けて記録する。
#     k5_unseeded : 改訂前の結果 (k = 5, k-means の seed 未固定)
#     k5_seeded   : k = 5 のまま k-means の seed だけ固定
#     k4_seeded   : 改訂後 (k = 4, seed 固定) = 現在の Figure 2
# =============================================================================
# Usage: Rscript src/compare_fig2_k.R \
#   <metrics_k5_unseeded.csv> <metrics_k5_seeded.csv> <metrics_k4.csv> <out_csv>
# =============================================================================

args <- commandArgs(trailingOnly = TRUE)
rd <- function(f, nm) {
  d <- read.csv(f, stringsAsFactors = FALSE)
  names(d)[names(d) == "value"] <- nm
  d
}
keys <- c("noise_level", "seed", "condition", "metric")
d <- Reduce(function(a, b) merge(a, b, by = keys),
            list(rd(args[1], "k5_unseeded"), rd(args[2], "k5_seeded"), rd(args[3], "k4_seeded")))
stopifnot(nrow(d) == nrow(read.csv(args[3])))

grp <- interaction(d$condition, d$noise_level, d$metric, drop = TRUE)
out <- do.call(rbind, lapply(split(d, grp), function(g) data.frame(
  condition = g$condition[1], noise_level = g$noise_level[1], metric = g$metric[1],
  n_seeds = nrow(g),
  mean_k5_unseeded = mean(g$k5_unseeded),
  mean_k5_seeded   = mean(g$k5_seeded),
  mean_k4_seeded   = mean(g$k4_seeded),
  # seed 固定の影響 (k = 5 のまま)
  diff_seed_fix        = mean(g$k5_seeded - g$k5_unseeded),
  maxabs_seed_fix      = max(abs(g$k5_seeded - g$k5_unseeded)),
  # k = 5 → 4 の影響 (どちらも seed 固定)
  diff_k4_minus_k5     = mean(g$k4_seeded - g$k5_seeded),
  maxabs_k4_minus_k5   = max(abs(g$k4_seeded - g$k5_seeded)),
  stringsAsFactors = FALSE)))
cond_order <- c("pls_paired", "guidedpls_correct", "guidedpls_partial", "guidedpls_random")
out <- out[order(match(out$condition, cond_order), out$noise_level, out$metric), ]
write.csv(out, args[4], row.names = FALSE)
cat(sprintf("rows: %d; max |seed-fix effect| = %.4g; max |k4 - k5| = %.4g\n",
            nrow(out), max(out$maxabs_seed_fix), max(out$maxabs_k4_minus_k5)))
cat("Done.\n")
