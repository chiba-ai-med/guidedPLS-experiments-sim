# =============================================================================
# 既存シミュレーション (src/simulate_data.R の CSV 出力) を revision 用の
# sim.rds に変換し、誤ラベル率を段階的に変えた metadata を追加する。
#
#   - X, 真のラベル, 既存の Y_correct / Y_partial / Y_random はそのまま使う
#     (既存 Figure 2 と同一の入力)
#   - 追加: frac ∈ fractions について、n*frac 個のサンプルのラベルを
#     「別のクラス」に置換 (既存 shuffle_partial と同じ規則)
#   - 既存の output/sim/<同名> が残っていれば X1 が一致するか確認して記録
# =============================================================================
# Usage: Rscript src/revision/corrupt_metadata.R \
#   <csv_sim_dir> <existing_sim_dir> <fractions(comma)> <noise> <seed> <out_rds>
# =============================================================================

args      <- commandArgs(trailingOnly = TRUE)
csv_dir   <- args[1]; exist_dir <- args[2]
fractions <- as.numeric(strsplit(args[3], ",")[[1]])
noise     <- as.numeric(args[4]); seed <- as.integer(args[5]); out_rds <- args[6]

rd  <- function(f) as.matrix(read.csv(file.path(csv_dir, f)))
lab <- function(f) read.csv(file.path(csv_dir, f))$class
X1 <- rd("X1.csv"); X2 <- rd("X2.csv")
z1 <- lab("labels_1.csv"); z2 <- lab("labels_2.csv")
K  <- length(unique(c(z1, z2)))
to_label <- function(Y) max.col(Y, ties.method = "first")

meta <- list()
for (q in c("correct", "partial", "random")) {
  meta[[q]] <- list(m1 = to_label(rd(sprintf("Y_%s_1.csv", q))),
                    m2 = to_label(rd(sprintf("Y_%s_2.csv", q))), K = K)
}
stopifnot(all(meta$correct$m1 == z1), all(meta$correct$m2 == z2))

# 既存 simulate_data.R::shuffle_partial と同じ規則
shuffle_partial <- function(z, K, frac) {
  z2 <- z
  n_swap <- round(length(z) * frac)
  if (n_swap < 1) return(z2)
  for (i in sample(seq_along(z), n_swap)) z2[i] <- sample(setdiff(seq_len(K), z[i]), 1)
  z2
}
for (f in fractions) {
  # metadata 破損用の独立な乱数列 (seed と frac のみに依存 → noise 間で共通)
  set.seed(100000L + 1000L * seed + as.integer(round(100 * f)))
  meta[[sprintf("frac%.2f", f)]] <-
    list(m1 = shuffle_partial(z1, K, f), m2 = shuffle_partial(z2, K, f), K = K)
}

# 既存データとの一致確認
same <- NA
ef <- file.path(exist_dir, "X1.csv")
if (file.exists(ef)) same <- isTRUE(all.equal(as.matrix(read.csv(ef)), X1, tolerance = 0))
cat(sprintf("identical to existing %s : %s\n", ef, same))

sim <- list(
  X1 = X1, X2 = X2, H1 = rd("H_truth_1.csv"), H2 = rd("H_truth_2.csv"),
  truth = setNames(list(list(z1 = z1, z2 = z2, K = K)), paste0("L", K)),
  meta = meta,
  paired = list(X1 = rd("X1_paired.csv"), X2 = rd("X2_paired.csv"),
                z = lab("labels_paired.csv"), H = rd("H_truth_paired.csv")),
  params = list(exp = "corruption", scenario = "base", noise = noise, seed = seed,
                mode = "existing_simulate_data.R", identical_to_existing = same,
                observed_mislabel = sapply(meta, function(m)
                  mean(c(m$m1 != z1, m$m2 != z2))))
)
dir.create(dirname(out_rds), recursive = TRUE, showWarnings = FALSE)
saveRDS(sim, out_rds)
print(round(sim$params$observed_mislabel, 3))
cat("Done.\n")
