# =============================================================================
# 実験 E: 時間を測った fit のスコアを、計測区間の外で solver = "svd" と照合する
#   (同じサイズ・同じ seed は同じ入力。符号は成分ごとに X1 と X2 共通)
# =============================================================================
# Usage: Rscript src/v131/check_cost_scores.R <scores_dir> <out_tsv>
# =============================================================================
args <- commandArgs(trailingOnly = TRUE); sdir <- args[1]; out <- args[2]
this_dir <- dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)))
source(file.path(this_dir, "..", "revision", "common.R")); source(file.path(this_dir, "compare_helpers.R"))
ref <- list.files(sdir, pattern = "^gpls_svd_p[0-9]+_rep[0-9]+\\.rds$")
rows <- list()
for (f in ref) for (m in c("gpls_qr", "gpls_irlba")) {
  g <- sub("^gpls_svd", m, f)
  if (!file.exists(file.path(sdir, g))) next
  a <- readRDS(file.path(sdir, f)); b <- readRDS(file.path(sdir, g))
  cs <- compare_scores(a$s1, a$s2, b$s1, b$s2); k <- ncol(a$s1)
  rows[[length(rows) + 1]] <- cbind(data.frame(
    p1 = as.integer(sub(".*_p([0-9]+)_rep.*", "\\1", f)), rep = as.integer(sub(".*_rep([0-9]+)\\.rds", "\\1", f)),
    reference = "gpls_svd", method = m, k = k), as.data.frame(cs)[, c("n_flip", "sign_mismatch", "maxabs_s1",
    "maxabs_s2", "n_elem", "n_exact", "n_within", "n_exceed", "subspace_sin_s1", "subspace_sin_s2", "crossdist_maxabs")],
    d_maxrel = max(abs(b$d[seq_len(k)] - a$d[seq_len(k)]) / a$d[seq_len(k)]))
}
tab <- do.call(rbind, rows); tab <- tab[order(tab$method, tab$p1, tab$rep), ]
write_tsv(tab, out); print(tab[, c("p1", "rep", "method", "maxabs_s1", "maxabs_s2", "n_exceed", "d_maxrel")])
