# =============================================================================
# 旧結果と v1.3.1 の結果を照合するためのヘルパー (比較専用。正式な計算には使わない)
# =============================================================================

# 許容誤差: |new - old| <= 1e-10 + 1e-8 * |old|
TOL_ABS <- 1e-10; TOL_REL <- 1e-8
classify_diff <- function(new, old) {
  d <- abs(new - old)
  ifelse(!is.finite(d), "nonfinite",
         ifelse(d == 0, "exact", ifelse(d <= TOL_ABS + TOL_REL * abs(old), "within", "exceed")))
}

# 成分ごとの符号。X1 と X2 に共通の符号を 1 つだけ決める (モダリティ別には合わせない)。
common_sign <- function(o1, o2, n1, n2) {
  s <- sign(colSums(o1 * n1) + colSums(o2 * n2)); s[s == 0] <- 1; s
}

# スコアの比較。符号は X1 と X2 に共通。要素ごとの絶対値は取らない。
compare_scores <- function(o1, o2, n1, n2) {
  stopifnot(identical(dim(o1), dim(n1)), identical(dim(o2), dim(n2)))
  sg <- common_sign(o1, o2, n1, n2)
  a1 <- sweep(n1, 2, sg, "*"); a2 <- sweep(n2, 2, sg, "*")
  cl <- c(classify_diff(a1, o1), classify_diff(a2, o2))
  # モダリティ別に符号を選んだ場合と一致するか (不一致 = モダリティ間で符号が食い違う)
  sg1 <- sign(colSums(o1 * n1)); sg2 <- sign(colSums(o2 * n2))
  # 列空間のずれ (最大主角の sin)
  sub <- function(o, n) {
    qo <- qr.Q(qr(o)); qn <- qr.Q(qr(n))
    max(svd(qn - qo %*% crossprod(qo, qn), nu = 0, nv = 0)$d)   # = sin(最大主角)
  }
  # モダリティ間距離 (全サンプル対) の差。符号・回転に依存しない。
  cd <- function(a, b) sqrt(pmax(outer(rowSums(a^2), rowSums(b^2), "+") - 2 * tcrossprod(a, b), 0))
  dc_o <- cd(o1, o2); dc_n <- cd(n1, n2)
  list(n_flip = sum(sg < 0), sign_mismatch = sum(sg1 != sg2),
       maxabs_s1 = max(abs(a1 - o1)), maxabs_s2 = max(abs(a2 - o2)),
       maxrel = max(abs(c(a1 - o1, a2 - o2)) / pmax(abs(c(o1, o2)), 1e-300 + TOL_ABS / TOL_REL)),
       n_elem = length(cl), n_exact = sum(cl == "exact"), n_within = sum(cl == "within"),
       n_exceed = sum(cl == "exceed"), n_nonfinite = sum(cl == "nonfinite"),
       subspace_sin_s1 = sub(o1, n1), subspace_sin_s2 = sub(o2, n2),
       crossdist_maxabs = max(abs(dc_n - dc_o)),
       crossdist_maxrel = max(abs(dc_n - dc_o) / pmax(dc_o, 1e-12)))
}

# 2 つの分割の不一致サンプル数 (クラスタ番号の置換は同一視)
partition_diff <- function(a, b) {
  tab <- table(a, b)
  length(a) - sum(apply(tab, 1, max))
}
