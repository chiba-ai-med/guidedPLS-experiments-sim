# =============================================================================
# Classical 2-block PLS on paired data (positive control)
#
# サンプルが両 modality で対応している前提:
#   M = X1^T X2  (p1 × p2)
#   SVD(M) → 共通 latent 方向 U (p1 × r), V (p2 × r)
#   scoreX1 = X1 %*% U,  scoreX2 = X2 %*% V
# =============================================================================
# Usage: Rscript src/run_pls_paired.R <sim_dir> <r_dim> <out_dir>
# =============================================================================

args    <- commandArgs(trailingOnly = TRUE)
sim_dir <- args[1]
r_dim   <- as.integer(args[2])
out_dir <- args[3]

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

cat(sprintf("=== 2-block PLS on paired data (r=%d) ===\n", r_dim))

X1 <- as.matrix(read.csv(file.path(sim_dir, "X1_paired.csv")))
X2 <- as.matrix(read.csv(file.path(sim_dir, "X2_paired.csv")))
stopifnot(nrow(X1) == nrow(X2))

# 中央化 (列平均を除く)
X1c <- scale(X1, center = TRUE, scale = FALSE)
X2c <- scale(X2, center = TRUE, scale = FALSE)

# Cross-covariance の SVD
M <- crossprod(X1c, X2c)                 # p1 × p2
sv <- svd(M, nu = r_dim, nv = r_dim)

scoreX1 <- X1c %*% sv$u                   # n × r
scoreX2 <- X2c %*% sv$v                   # n × r
colnames(scoreX1) <- paste0("LV", seq_len(r_dim))
colnames(scoreX2) <- paste0("LV", seq_len(r_dim))

write.csv(scoreX1, file.path(out_dir, "scoreX1.csv"), row.names = FALSE)
write.csv(scoreX2, file.path(out_dir, "scoreX2.csv"), row.names = FALSE)
save(sv, file = file.path(out_dir, "model.RData"))

cat(sprintf("scoreX1=%dx%d  scoreX2=%dx%d\n",
            nrow(scoreX1), ncol(scoreX1), nrow(scoreX2), ncol(scoreX2)))
cat("Done.\n")
