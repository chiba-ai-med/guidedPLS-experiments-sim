# =============================================================================
# Run guided-PLS on (X1, X2, Y1, Y2) and save scores + model
# =============================================================================
# Usage: Rscript src/run_guidedpls.R \
#   <sim_dir> <quality> <r_dim> <out_dir> <rlib> <version> <sha> <solver>
#
# quality ∈ {correct, partial, random}.  選んだ Y_{quality}_{1,2}.csv を読む。
# guidedPLS は <rlib> の専用ライブラリ (v1.3.1, 固定 SHA) から読み込み、
# 版が違えば停止する。2026-12-22 までは conda 環境の v1.2.0 (full SVD) を
# 使っていた (その結果は output/analysis/ に残してある)。
# =============================================================================

args     <- commandArgs(trailingOnly = TRUE)
sim_dir  <- args[1]
quality  <- args[2]
r_dim    <- as.integer(args[3])
out_dir  <- args[4]
rlib     <- args[5]; version <- args[6]; sha <- args[7]; solver <- args[8]

this_dir <- dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)))
source(file.path(this_dir, "v131", "use_v131.R"))
pk <- use_guidedpls_v131(rlib, version, sha)

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

cat(sprintf("=== guidedPLS (quality=%s, r=%d, solver=%s) ===\n", quality, r_dim, solver))

X1 <- as.matrix(read.csv(file.path(sim_dir, "X1.csv")))
X2 <- as.matrix(read.csv(file.path(sim_dir, "X2.csv")))
Y1 <- as.matrix(read.csv(file.path(sim_dir, sprintf("Y_%s_1.csv", quality))))
Y2 <- as.matrix(read.csv(file.path(sim_dir, sprintf("Y_%s_2.csv", quality))))

cat(sprintf("X1=%dx%d  X2=%dx%d  Y1=%dx%d  Y2=%dx%d\n",
            nrow(X1), ncol(X1), nrow(X2), ncol(X2),
            nrow(Y1), ncol(Y1), nrow(Y2), ncol(Y2)))

k <- min(r_dim, ncol(Y1), ncol(Y2))
out <- guidedPLS::guidedPLS(X1, X2, Y1, Y2, k = k, solver = solver,
                            sumcor = FALSE, cortest = FALSE)

scoreX1 <- out$scoreX1
scoreX2 <- out$scoreX2

write.csv(scoreX1, file.path(out_dir, "scoreX1.csv"), row.names = FALSE)
write.csv(scoreX2, file.path(out_dir, "scoreX2.csv"), row.names = FALSE)
save(out, file = file.path(out_dir, "model.RData"))
writeLines(c(sprintf("guidedPLS\t%s\t%s\t%s", pk$version, pk$sha, pk$path),
             sprintf("solver\t%s", solver),
             paste(names(runtime_info()), runtime_info(), sep = "\t")),
           file.path(out_dir, "run_info.tsv"))

cat(sprintf("scoreX1=%dx%d  scoreX2=%dx%d\n",
            nrow(scoreX1), ncol(scoreX1), nrow(scoreX2), ncol(scoreX2)))
cat("Done.\n")
