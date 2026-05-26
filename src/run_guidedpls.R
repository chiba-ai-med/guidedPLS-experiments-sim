# =============================================================================
# Run guided-PLS on (X1, X2, Y1, Y2) and save scores + model
# =============================================================================
# Usage: Rscript src/run_guidedpls.R \
#   <sim_dir> <quality> <r_dim> <out_dir>
#
# quality ∈ {correct, partial, random}.  選んだ Y_{quality}_{1,2}.csv を読む。
# =============================================================================

suppressPackageStartupMessages({
  library(guidedPLS)
})

args     <- commandArgs(trailingOnly = TRUE)
sim_dir  <- args[1]
quality  <- args[2]
r_dim    <- as.integer(args[3])
out_dir  <- args[4]

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

cat(sprintf("=== guidedPLS (quality=%s, r=%d) ===\n", quality, r_dim))

X1 <- as.matrix(read.csv(file.path(sim_dir, "X1.csv")))
X2 <- as.matrix(read.csv(file.path(sim_dir, "X2.csv")))
Y1 <- as.matrix(read.csv(file.path(sim_dir, sprintf("Y_%s_1.csv", quality))))
Y2 <- as.matrix(read.csv(file.path(sim_dir, sprintf("Y_%s_2.csv", quality))))

cat(sprintf("X1=%dx%d  X2=%dx%d  Y1=%dx%d  Y2=%dx%d\n",
            nrow(X1), ncol(X1), nrow(X2), ncol(X2),
            nrow(Y1), ncol(Y1), nrow(Y2), ncol(Y2)))

k_use <- min(r_dim, ncol(Y1), ncol(Y2))
out <- guidedPLS(X1 = X1, X2 = X2, Y1 = Y1, Y2 = Y2,
                 k = k_use, cortest = FALSE, verbose = FALSE)

scoreX1 <- out$scoreX1
scoreX2 <- out$scoreX2

write.csv(scoreX1, file.path(out_dir, "scoreX1.csv"), row.names = FALSE)
write.csv(scoreX2, file.path(out_dir, "scoreX2.csv"), row.names = FALSE)
save(out, file = file.path(out_dir, "model.RData"))

cat(sprintf("scoreX1=%dx%d  scoreX2=%dx%d\n",
            nrow(scoreX1), ncol(scoreX1), nrow(scoreX2), ncol(scoreX2)))
cat("Done.\n")
