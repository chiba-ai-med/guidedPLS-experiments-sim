# =============================================================================
# Simulated data generator
#   - diagonal variant : X1, X2 は別サンプル/別 feature (現行 guidedPLS 用)
#   - paired variant   : 同一サンプル × 別 feature (PLS positive control 用)
# =============================================================================
# Usage: Rscript src/simulate_data.R \
#   <out_dir> <n_per_class> <n_classes> <n_features_x1> <n_features_x2> \
#   <latent_dim> <noise_level> <partial_noise_fraction> <seed>
# =============================================================================

args <- commandArgs(trailingOnly = TRUE)
out_dir         <- args[1]
n_per_class     <- as.integer(args[2])
n_classes       <- as.integer(args[3])
p1              <- as.integer(args[4])
p2              <- as.integer(args[5])
r_latent        <- as.integer(args[6])
noise_level     <- as.numeric(args[7])
partial_frac    <- as.numeric(args[8])
seed            <- as.integer(args[9])

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
set.seed(seed)

cat("=== Simulate data ===\n")
cat(sprintf("seed=%d  K=%d  n/class=%d  p1=%d  p2=%d  r=%d  noise=%.2f\n",
            seed, n_classes, n_per_class, p1, p2, r_latent, noise_level))

# =========================================================================
# 共通: K クラス中心を r 次元 latent 空間に置く
# =========================================================================
class_centers <- matrix(rnorm(n_classes * r_latent, sd = 2.0),
                        nrow = n_classes, ncol = r_latent)

gen_H <- function(z) {
  class_centers[z, , drop = FALSE] +
    matrix(rnorm(length(z) * r_latent, sd = 0.3), length(z), r_latent)
}
ortho_W <- function(p, r) {
  qr.Q(qr(matrix(rnorm(p * r), nrow = p, ncol = r)))[, seq_len(r), drop = FALSE]
}
add_noise <- function(X, sd) X + matrix(rnorm(prod(dim(X)), sd = sd),
                                        nrow = nrow(X), ncol = ncol(X))

# =========================================================================
# (A) diagonal variant: X1, X2 は独立サンプル & 独立 feature loading
# =========================================================================
n <- n_per_class * n_classes
z1 <- sample(rep(seq_len(n_classes), each = n_per_class))
z2 <- sample(rep(seq_len(n_classes), each = n_per_class))

H1 <- gen_H(z1); H2 <- gen_H(z2)
W1 <- ortho_W(p1, r_latent); W2 <- ortho_W(p2, r_latent)
X1 <- add_noise(H1 %*% t(W1), noise_level)
X2 <- add_noise(H2 %*% t(W2), noise_level)

rownames(X1) <- paste0("s1_", seq_len(n))
rownames(X2) <- paste0("s2_", seq_len(n))
colnames(X1) <- paste0("f1_", seq_len(p1))
colnames(X2) <- paste0("f2_", seq_len(p2))

# Y バリアント生成 (one-hot, n × K)
one_hot <- function(z, K) {
  M <- matrix(0L, nrow = length(z), ncol = K)
  M[cbind(seq_along(z), z)] <- 1L
  colnames(M) <- paste0("class", seq_len(K))
  M
}
shuffle_partial <- function(z, K, frac) {
  z2 <- z
  n_swap <- round(length(z) * frac)
  if (n_swap < 1) return(z2)
  for (i in sample(seq_along(z), n_swap)) {
    z2[i] <- sample(setdiff(seq_len(K), z[i]), 1)
  }
  z2
}

Y_correct_1 <- one_hot(z1, n_classes); Y_correct_2 <- one_hot(z2, n_classes)
Y_partial_1 <- one_hot(shuffle_partial(z1, n_classes, partial_frac), n_classes)
Y_partial_2 <- one_hot(shuffle_partial(z2, n_classes, partial_frac), n_classes)
Y_random_1  <- one_hot(sample(z1), n_classes)
Y_random_2  <- one_hot(sample(z2), n_classes)

# =========================================================================
# (B) paired variant: 同一 n サンプル を両 modality で観測 (PLS の理想ケース)
#     共有 latent H_paired、別 loading W1_p / W2_p
# =========================================================================
z_paired <- sample(rep(seq_len(n_classes), each = n_per_class))
H_paired <- gen_H(z_paired)
W1_p <- ortho_W(p1, r_latent); W2_p <- ortho_W(p2, r_latent)
X1_paired <- add_noise(H_paired %*% t(W1_p), noise_level)
X2_paired <- add_noise(H_paired %*% t(W2_p), noise_level)

rownames(X1_paired) <- paste0("sp_", seq_len(n))
rownames(X2_paired) <- paste0("sp_", seq_len(n))
colnames(X1_paired) <- paste0("f1p_", seq_len(p1))
colnames(X2_paired) <- paste0("f2p_", seq_len(p2))

# =========================================================================
# 保存
# =========================================================================
w <- function(obj, fname) write.csv(obj, file.path(out_dir, fname), row.names = FALSE)
# diagonal
w(X1, "X1.csv"); w(X2, "X2.csv")
w(H1, "H_truth_1.csv"); w(H2, "H_truth_2.csv")
w(Y_correct_1, "Y_correct_1.csv"); w(Y_correct_2, "Y_correct_2.csv")
w(Y_partial_1, "Y_partial_1.csv"); w(Y_partial_2, "Y_partial_2.csv")
w(Y_random_1,  "Y_random_1.csv");  w(Y_random_2,  "Y_random_2.csv")
write.csv(data.frame(sample = rownames(X1), class = z1),
          file.path(out_dir, "labels_1.csv"), row.names = FALSE)
write.csv(data.frame(sample = rownames(X2), class = z2),
          file.path(out_dir, "labels_2.csv"), row.names = FALSE)
# paired
w(X1_paired, "X1_paired.csv"); w(X2_paired, "X2_paired.csv")
w(H_paired, "H_truth_paired.csv")
write.csv(data.frame(sample = rownames(X1_paired), class = z_paired),
          file.path(out_dir, "labels_paired.csv"), row.names = FALSE)

cat(sprintf("Wrote: %s\n", normalizePath(out_dir)))
cat(sprintf("  diagonal: X1=%dx%d, X2=%dx%d (rows independent)\n",
            n, p1, n, p2))
cat(sprintf("  paired  : X1=%dx%d, X2=%dx%d (rows correspond 1:1)\n",
            n, p1, n, p2))
cat("Done.\n")
