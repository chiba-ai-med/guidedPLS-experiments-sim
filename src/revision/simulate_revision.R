# =============================================================================
# Revision 用シミュレーションデータ生成 (diagonal variant)
#
# 生成モデルは既存 src/simulate_data.R と同じ:
#   H_m = class_center[z_m] + N(0, within_sd^2)        (n × r)
#   X_m = H_m W_m^T + N(0, noise^2),  W_m: 列直交 (p_m × r), モダリティ間で独立
#
# 評価用 ground-truth (truth) と guided 手法に入力する metadata (meta) を
# 別のスロットに分けて保存する。
#
# scenario (config/config_revision.yaml の experiments.<exp>.scenarios.<name>):
#   mode: hierarchy  — 真のクラスは最も細かい階層。metadata は各階層のラベル
#                      (潜在構造を固定したまま metadata の粒度だけを変える)
#   mode: flat       — 真のクラス = metadata。クラスサイズはモダリティごとに指定
# =============================================================================
# Usage: Rscript src/revision/simulate_revision.R \
#   <config.yaml> <exp> <scenario> <noise> <seed> <out_rds>
# =============================================================================

args     <- commandArgs(trailingOnly = TRUE)
cfg_f    <- args[1]; exp_name <- args[2]; scen_name <- args[3]
noise    <- as.numeric(args[4]); seed <- as.integer(args[5]); out_rds <- args[6]

cfg  <- yaml::read_yaml(cfg_f)
ex   <- cfg$experiments[[exp_name]]
sc   <- ex$scenarios[[scen_name]]
p1   <- as.integer(cfg$n_features_x1); p2 <- as.integer(cfg$n_features_x2)
r    <- as.integer(sc$latent_dim)
wsd  <- as.numeric(cfg$latent_within_sd)

dir.create(dirname(out_rds), recursive = TRUE, showWarnings = FALSE)
set.seed(seed)
cat(sprintf("=== simulate (%s / %s) noise=%.2f seed=%d ===\n",
            exp_name, scen_name, noise, seed))

ortho_W <- function(p, r)
  qr.Q(qr(matrix(rnorm(p * r), nrow = p, ncol = r)))[, seq_len(r), drop = FALSE]
add_noise <- function(X, sd) X + matrix(rnorm(prod(dim(X)), sd = sd), nrow(X), ncol(X))

if (sc$mode == "hierarchy") {
  # ---- 階層的クラス中心: levels = c(3, 5, 10, 20) など ---------------------
  levels   <- as.integer(unlist(sc$levels))
  level_sd <- as.numeric(unlist(sc$level_sd))
  stopifnot(length(levels) == length(level_sd), all(diff(levels) > 0))
  centers <- matrix(rnorm(levels[1] * r, sd = level_sd[1]), levels[1], r)
  # anc[[l]][j] = 最も細かいクラス j が階層 l で属するカテゴリ
  parent_of <- list()
  for (l in seq_along(levels)[-1]) {
    n_par <- levels[l - 1]; n_chi <- levels[l]
    cnt <- rep(n_chi %/% n_par, n_par)
    if (n_chi %% n_par > 0) cnt[seq_len(n_chi %% n_par)] <- cnt[seq_len(n_chi %% n_par)] + 1
    par <- rep(seq_len(n_par), times = cnt)          # 子 → 親
    parent_of[[l]] <- par
    centers <- centers[par, , drop = FALSE] +
      matrix(rnorm(n_chi * r, sd = level_sd[l]), n_chi, r)
  }
  K_fine <- levels[length(levels)]
  anc <- vector("list", length(levels)); anc[[length(levels)]] <- seq_len(K_fine)
  for (l in rev(seq_along(levels))[-1]) anc[[l]] <- parent_of[[l + 1]][anc[[l + 1]]]
  n1_k <- rep(as.integer(sc$n_per_fine), K_fine); n2_k <- n1_k
} else if (sc$mode == "flat") {
  n1_k <- as.integer(unlist(sc$sizes_x1)); n2_k <- as.integer(unlist(sc$sizes_x2))
  stopifnot(length(n1_k) == length(n2_k))
  K_fine  <- length(n1_k)
  centers <- matrix(rnorm(K_fine * r, sd = as.numeric(sc$center_sd)), K_fine, r)
  levels  <- K_fine; anc <- list(seq_len(K_fine))
} else stop("unknown mode: ", sc$mode)

z1 <- sample(rep(seq_len(K_fine), times = n1_k))
z2 <- sample(rep(seq_len(K_fine), times = n2_k))
gen_H <- function(z) centers[z, , drop = FALSE] +
  matrix(rnorm(length(z) * r, sd = wsd), length(z), r)
H1 <- gen_H(z1); H2 <- gen_H(z2)
W1 <- ortho_W(p1, r); W2 <- ortho_W(p2, r)
X1 <- add_noise(H1 %*% t(W1), noise); X2 <- add_noise(H2 %*% t(W2), noise)
rownames(X1) <- paste0("s1_", seq_len(nrow(X1))); colnames(X1) <- paste0("f1_", seq_len(p1))
rownames(X2) <- paste0("s2_", seq_len(nrow(X2))); colnames(X2) <- paste0("f2_", seq_len(p2))

# ---- truth (評価用) と meta (guided 手法への入力) -------------------------
truth <- list(); meta <- list()
for (l in seq_along(levels)) {
  nm <- paste0("L", levels[l])
  truth[[nm]] <- list(z1 = anc[[l]][z1], z2 = anc[[l]][z2], K = levels[l])
}
if (sc$mode == "hierarchy") {
  for (l in seq_along(levels))
    meta[[paste0("K", levels[l])]] <-
      list(m1 = anc[[l]][z1], m2 = anc[[l]][z2], K = levels[l])
} else {
  meta[["correct"]] <- list(m1 = z1, m2 = z2, K = K_fine)
}

sim <- list(X1 = X1, X2 = X2, H1 = H1, H2 = H2, truth = truth, meta = meta,
            params = list(exp = exp_name, scenario = scen_name, noise = noise,
                          seed = seed, mode = sc$mode, latent_dim = r,
                          sizes_x1 = n1_k, sizes_x2 = n2_k, levels = levels,
                          centers = centers))
saveRDS(sim, out_rds)
cat(sprintf("X1=%dx%d X2=%dx%d  K_fine=%d  truth={%s}  meta={%s}\n",
            nrow(X1), ncol(X1), nrow(X2), ncol(X2), K_fine,
            paste(names(truth), collapse = ","), paste(names(meta), collapse = ",")))
cat("Done.\n")
