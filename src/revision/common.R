# =============================================================================
# Revision experiments — 共通ヘルパー (I/O, one-hot, 評価指標)
#
# ARI / NMI / kNN label transfer は既存 src/evaluate.R の実装をそのまま移植
# (既存 Figure 2 と同一の定義)。追加: macro-F1, per-class 指標, 乱数 seed 固定。
# =============================================================================

# private library (guidedPLS v1.2.1 + iTensor) を先頭に追加
use_revision_lib <- function(lib_dir) {
  if (!is.null(lib_dir) && nzchar(lib_dir) && dir.exists(lib_dir))
    .libPaths(c(normalizePath(lib_dir), .libPaths()))
  invisible(.libPaths())
}

# ラベルベクトル (1..K の整数) → one-hot (n × K)。空カテゴリも列として残す。
one_hot <- function(z, K) {
  M <- matrix(0, nrow = length(z), ncol = K)
  M[cbind(seq_along(z), z)] <- 1
  colnames(M) <- paste0("class", seq_len(K))
  M
}

write_tsv <- function(df, path) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  write.table(df, path, sep = "\t", quote = FALSE, row.names = FALSE)
}
read_tsv <- function(path) {
  read.delim(path, stringsAsFactors = FALSE, check.names = FALSE)
}

# -------------------------------------------------------------------------
# 既存 evaluate.R と同一の ARI / NMI
# -------------------------------------------------------------------------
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
  nz <- pij > 0
  mi <- sum(pij[nz] * log(pij[nz] / outer(pi_, pj_)[nz]))
  denom <- sqrt(H(pi_) * H(pj_))
  if (denom == 0) return(0)
  mi / denom
}

# k-means (既存と同じ: centers = 真のクラス数, nstart = 20, iter.max = 100)
cluster_assess <- function(score, z_true, K) {
  if (nrow(unique(score)) < K) return(list(ARI = NA_real_, NMI = NA_real_))
  km <- suppressWarnings(kmeans(score, centers = K, nstart = 20, iter.max = 100))
  list(ARI = ari_score(km$cluster, z_true), NMI = nmi_score(km$cluster, z_true))
}

# cross-modal kNN label transfer の予測ラベル (既存と同じ: Euclid, 多数決)
knn_predict <- function(src_score, tgt_score, src_lbl, k) {
  k <- min(k, nrow(src_score))
  nn <- RANN::nn2(data = src_score, query = tgt_score, k = k)$nn.idx
  if (k == 1) nn <- matrix(nn, ncol = 1)
  apply(nn, 1, function(idxs) {
    tab <- table(src_lbl[idxs]); names(tab)[which.max(tab)]
  })
}

# per-class recall (= per-class accuracy) / precision / F1 と macro-F1
#   クラス集合は target 側の真ラベルに現れるクラス
per_class_stats <- function(pred, truth) {
  pred <- as.character(pred); truth <- as.character(truth)
  cls <- sort(unique(truth))
  out <- lapply(cls, function(cl) {
    tp <- sum(pred == cl & truth == cl)
    n_true <- sum(truth == cl); n_pred <- sum(pred == cl)
    rec  <- tp / n_true
    prec <- if (n_pred > 0) tp / n_pred else 0
    f1   <- if (prec + rec > 0) 2 * prec * rec / (prec + rec) else 0
    data.frame(class = cl, n_target = n_true, recall = rec,
               precision = prec, f1 = f1, stringsAsFactors = FALSE)
  })
  do.call(rbind, out)
}

# 既存 evaluate.R と同一の latent-cor
latent_cor <- function(score, H) {
  C <- suppressWarnings(abs(cor(score, H)))
  C[is.na(C)] <- 0
  mean(apply(C, 1, max))
}

# 成分ごとの相関比 eta^2 (クラス間分散 / 全分散)
eta2 <- function(x, z) {
  tot <- sum((x - mean(x))^2)
  if (tot <= 0) return(NA_real_)
  m <- tapply(x, z, mean); n <- tapply(x, z, length)
  sum(n * (m - mean(x))^2) / tot
}

# 特異値列からのランク指標
rank_stats <- function(d, tol = 1e-8) {
  d <- d[is.finite(d)]
  if (length(d) == 0 || d[1] <= 0)
    return(c(numerical_rank = 0, entropy_rank = NA, participation_ratio = NA))
  dd <- d[d > tol * d[1]]
  p  <- dd / sum(dd)
  c(numerical_rank      = length(dd),
    entropy_rank        = exp(-sum(p * log(p))),        # Roy & Vetterli (2007)
    participation_ratio = sum(dd^2)^2 / sum(dd^4))
}

# プロセスのピーク RSS (MB) — /proc/self/status の VmHWM
peak_rss_mb <- function() {
  l <- tryCatch(readLines("/proc/self/status"), error = function(e) character(0))
  v <- grep("^VmHWM:", l, value = TRUE)
  if (length(v) == 0) return(NA_real_)
  as.numeric(gsub("[^0-9]", "", v)) / 1024
}
