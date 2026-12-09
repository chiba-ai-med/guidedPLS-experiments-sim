# =============================================================================
# Evaluation: ARI / NMI / silhouette / latent-cor / cross-modal kNN transfer
# =============================================================================
# Usage: Rscript src/evaluate.R \
#   <scoreX1.csv> <scoreX2.csv> \
#   <labels_1.csv> <labels_2.csv> \
#   <H_truth_1.csv> <H_truth_2.csv> \
#   <condition_label> <knn_k> <out_csv> [kmeans_seed]
#
# k-means の乱数 seed は kmeans_seed (既定 1; workflow はデータセットの seed を渡す)
# で固定する。src/revision/evaluate_revision.R と同じ規則。
# =============================================================================

suppressPackageStartupMessages({
  library(cluster)
  library(RANN)
})

args     <- commandArgs(trailingOnly = TRUE)
s1_f     <- args[1]; s2_f   <- args[2]
lab1_f   <- args[3]; lab2_f <- args[4]
h1_f     <- args[5]; h2_f   <- args[6]
cond_lbl <- args[7]
knn_k    <- as.integer(args[8])
out_csv  <- args[9]
km_seed  <- if (length(args) >= 10) as.integer(args[10]) else 1L

dir.create(dirname(out_csv), recursive = TRUE, showWarnings = FALSE)

cat(sprintf("=== evaluate (%s) ===\n", cond_lbl))

scoreX1 <- as.matrix(read.csv(s1_f))
scoreX2 <- as.matrix(read.csv(s2_f))
H1      <- as.matrix(read.csv(h1_f))
H2      <- as.matrix(read.csv(h2_f))
z1      <- read.csv(lab1_f)$class
z2      <- read.csv(lab2_f)$class

# --- helpers ---
ari_score <- function(a, b) {
  tab <- table(a, b); n <- sum(tab)
  comb2 <- function(x) sum(choose(x, 2))
  ai <- rowSums(tab); bj <- colSums(tab)
  idx     <- comb2(c(tab))
  exp_idx <- comb2(ai) * comb2(bj) / comb2(n)
  max_idx <- (comb2(ai) + comb2(bj)) / 2
  if (max_idx == exp_idx) return(0)
  (idx - exp_idx) / (max_idx - exp_idx)
}
nmi_score <- function(a, b) {
  tab <- table(a, b); n <- sum(tab); pij <- tab / n
  pi_ <- rowSums(pij); pj_ <- colSums(pij)
  H <- function(p) { p <- p[p > 0]; -sum(p * log(p)) }
  mi <- 0
  for (i in seq_len(nrow(pij))) for (j in seq_len(ncol(pij))) {
    if (pij[i, j] > 0) mi <- mi + pij[i, j] * log(pij[i, j] / (pi_[i] * pj_[j]))
  }
  denom <- sqrt(H(pi_) * H(pj_))
  if (denom == 0) return(0)
  mi / denom
}
cluster_assess <- function(score, z_true, K) {
  set.seed(km_seed)   # k-means の初期値を固定 (再現性)
  km <- kmeans(score, centers = K, nstart = 20, iter.max = 100)
  list(
    ARI = ari_score(km$cluster, z_true),
    NMI = nmi_score(km$cluster, z_true),
    silhouette = mean(silhouette(km$cluster, dist(score))[, "sil_width"])
  )
}
latent_cor <- function(score, H) {
  C <- abs(cor(score, H))
  mean(apply(C, 1, max))
}
knn_transfer <- function(src_score, tgt_score, src_lbl, tgt_lbl, k) {
  k <- min(k, nrow(src_score))
  nn <- RANN::nn2(data = src_score, query = tgt_score, k = k)$nn.idx
  pred <- apply(nn, 1, function(idxs) {
    tab <- table(src_lbl[idxs]); names(tab)[which.max(tab)]
  })
  mean(as.character(pred) == as.character(tgt_lbl))
}

K <- length(unique(c(z1, z2)))
c1 <- cluster_assess(scoreX1, z1, K)
c2 <- cluster_assess(scoreX2, z2, K)
lc1 <- latent_cor(scoreX1, H1)
lc2 <- latent_cor(scoreX2, H2)
acc_1to2 <- knn_transfer(scoreX1, scoreX2, z1, z2, knn_k)
acc_2to1 <- knn_transfer(scoreX2, scoreX1, z2, z1, knn_k)

metrics <- data.frame(
  condition = cond_lbl,
  metric = c("ARI_X1", "ARI_X2", "NMI_X1", "NMI_X2",
             "silhouette_X1", "silhouette_X2",
             "latent_cor_X1", "latent_cor_X2",
             "knn_acc_1to2", "knn_acc_2to1", "knn_acc_mean"),
  value = c(c1$ARI, c2$ARI, c1$NMI, c2$NMI,
            c1$silhouette, c2$silhouette,
            lc1, lc2,
            acc_1to2, acc_2to1, (acc_1to2 + acc_2to1) / 2),
  stringsAsFactors = FALSE
)
write.csv(metrics, out_csv, row.names = FALSE)
print(metrics)
cat("Done.\n")
