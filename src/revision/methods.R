# =============================================================================
# Revision experiments — 手法の実装
#
# 行列の向きはパッケージと同じ: X = samples × features, Y = samples × categories
# (原稿の記法 X ∈ R^{features × samples} の転置)。
#
#   gpls        : guidedPLS::guidedPLS() そのもの (既存手法 = positive control)
#   gpls_core   : .initguidedPLS + SVD の実験側レプリカ。クラスサイズ正規化
#                 norm ∈ {none, sqrt, mean} を挿入できる。none はパッケージと一致。
#   aggpca      : Metadata-aggregated PCA (クラス平均 → 連結 → SVD → 射影)
#   gcca_pkg    : guidedPLS::guidedPLS(sumcor = TRUE) そのもの (v1.2.1 以降で動作)
#   gcca_pos    : パッケージと同じ一般化固有値問題。固有値の選択だけを
#                 「正の固有値の上位 k 個」に変えた実験側の版 (±対の重複を除去)
#   pls_paired  : 既存 src/run_pls_paired.R と同じ計算 (paired 参照)
#
# すべての fit は list(s1, s2, d, k, trunc) を返す。
#   s1, s2 : サンプル単位スコア (n × k)
#   d      : 特異値 / 固有値
#   trunc  : function(kk) → 先頭 kk 成分に切り詰めたスコア list(s1, s2)
# =============================================================================

.trunc_cols <- function(s1, s2) {
  function(kk) list(s1 = s1[, seq_len(kk), drop = FALSE],
                    s2 = s2[, seq_len(kk), drop = FALSE])
}

# -------------------------------------------------------------------------
# guided-PLS (パッケージ, 既存手法)
# -------------------------------------------------------------------------
fit_gpls <- function(X1, X2, Y1, Y2, k) {
  out <- guidedPLS::guidedPLS(X1 = X1, X2 = X2, Y1 = Y1, Y2 = Y2, k = k,
                              cortest = FALSE, verbose = FALSE)
  s1 <- out$scoreX1; s2 <- out$scoreX2
  list(s1 = s1, s2 = s2, d = out$res$d, k = k, trunc = .trunc_cols(s1, s2),
       w1 = out$loadingYX1, w2 = out$loadingYX2)
}

# -------------------------------------------------------------------------
# guided-PLS の前処理 (パッケージ .initguidedPLS の dense path と同じ手順)
#   1. X を行 (サンプル) 方向に標準化
#   2. カテゴリ集約  G = D^{-a} Y^T X~   (K × p)
#        a = 0   : カテゴリ和      (none, パッケージの挙動)
#        a = 1/2 : 和 / sqrt(n_k)  (sqrt)
#        a = 1   : カテゴリ平均    (mean)
#   3. G の各列 (特徴量) をカテゴリ方向に中心化・単位分散化
#   4. M = G1^T G2   (p1 × p2)
#
# パッケージは 2. の前に Y を行方向に標準化する (Y~ = (Y − 1/K)/s_K)。
# one-hot では s_K が全行共通の定数で、(Y − 1/K) による差は 3. の中心化で
# 消えるため、a = 0 の G はパッケージの YX と一致する (test_tiny.R で確認)。
# -------------------------------------------------------------------------
gpls_cross_matrix <- function(X1, X2, Y1, Y2, norm = "none") {
  a <- c(none = 0, sqrt = 0.5, mean = 1)[[norm]]
  agg <- function(X, Y) {
    Xs <- t(scale(t(X), center = TRUE, scale = TRUE))
    nk <- colSums(Y)
    G  <- crossprod(Y, Xs)                       # K × p (カテゴリ和)
    w  <- ifelse(nk > 0, nk^(-a), 0)
    G  <- G * w                                  # 行 k を n_k^a で除算
    G  <- scale(G, center = TRUE, scale = TRUE)
    G[!is.finite(G)] <- 0
    G
  }
  G1 <- agg(X1, Y1); G2 <- agg(X2, Y2)
  list(G1 = G1, G2 = G2, M = crossprod(G1, G2))
}

fit_gpls_core <- function(X1, X2, Y1, Y2, k, norm = "none") {
  cm <- gpls_cross_matrix(X1, X2, Y1, Y2, norm)
  sv <- svd(cm$M)
  u <- sv$u[, seq_len(k), drop = FALSE]; v <- sv$v[, seq_len(k), drop = FALSE]
  s1 <- X1 %*% u; s2 <- X2 %*% v               # パッケージと同じく生の X を射影
  list(s1 = s1, s2 = s2, d = sv$d, k = k, trunc = .trunc_cols(s1, s2),
       w1 = u, w2 = v)
}

# -------------------------------------------------------------------------
# Metadata-aggregated PCA
#   1. カテゴリ平均  A_m (K × p_m)
#   2. カテゴリ方向に中心化 (カテゴリ平均の単純平均 mu_m を引く)
#   3. ブロックスケーリング: A_m / ||A_m||_F  (モダリティ間のスケール差・
#      特徴量数の差を除く。各ブロックの全分散を 1 に揃える)
#   4. B = [A_1 / b_1 , A_2 / b_2]  (K × (p1+p2)) を SVD:  B = V S L^T
#   5. loading L を L_1 (p1 × k), L_2 (p2 × k) に分割
#   6. サンプルを同じ変換 (X_m − mu_m)/b_m のあと射影
#        proj = "unit": Z_m = X~_m L_m diag(1/||l_mj||)   (単位ノルム loading)
#        proj = "ls"  : Z_m = X~_m L_m (L_m^T L_m)^{-1}    (最小二乗射影)
#      "ls" では両モダリティのカテゴリ重心が共通座標 V S に厳密に一致する。
# -------------------------------------------------------------------------
fit_aggpca <- function(X1, X2, Y1, Y2, k, proj = "unit") {
  prep <- function(X, Y) {
    nk <- colSums(Y)
    A  <- crossprod(Y, X) / pmax(nk, 1)          # K × p カテゴリ平均
    present <- nk > 0
    mu <- colMeans(A[present, , drop = FALSE])
    Ac <- sweep(A, 2, mu)
    Ac[!present, ] <- 0                          # 空カテゴリは寄与させない
    b  <- sqrt(sum(Ac^2))
    list(B = Ac / b, mu = mu, b = b)
  }
  a1 <- prep(X1, Y1); a2 <- prep(X2, Y2)
  p1 <- ncol(X1); p2 <- ncol(X2)
  sv <- svd(cbind(a1$B, a2$B))                   # K × (p1+p2)
  L  <- sv$v
  if (ncol(L) < k) stop("aggpca: k exceeds the number of categories")
  L1 <- L[seq_len(p1), , drop = FALSE]; L2 <- L[p1 + seq_len(p2), , drop = FALSE]
  Xt1 <- sweep(X1, 2, a1$mu) / a1$b
  Xt2 <- sweep(X2, 2, a2$mu) / a2$b
  project <- function(Xt, Lm, kk) {
    Lk <- Lm[, seq_len(kk), drop = FALSE]
    if (proj == "unit") {
      Xt %*% sweep(Lk, 2, sqrt(colSums(Lk^2)), "/")
    } else {
      Xt %*% Lk %*% solve(crossprod(Lk))
    }
  }
  tr <- function(kk) list(s1 = project(Xt1, L1, kk), s2 = project(Xt2, L2, kk))
  s <- tr(k)
  list(s1 = s$s1, s2 = s$s2, d = sv$d, k = k, trunc = tr, w1 = L1, w2 = L2)
}

# -------------------------------------------------------------------------
# Metadata-guided CCA (パッケージ, sumcor = TRUE)
# -------------------------------------------------------------------------
fit_gcca_pkg <- function(X1, X2, Y1, Y2, k, lambda = 1e-6) {
  out <- guidedPLS::guidedPLS(X1 = X1, X2 = X2, Y1 = Y1, Y2 = Y2, k = k,
                              cortest = FALSE, sumcor = TRUE, lambda = lambda,
                              verbose = FALSE)
  s1 <- out$scoreX1; s2 <- out$scoreX2
  list(s1 = s1, s2 = s2, d = out$res$d, k = k, trunc = .trunc_cols(s1, s2),
       w1 = out$loadingYX1, w2 = out$loadingYX2)
}

# -------------------------------------------------------------------------
# Metadata-guided CCA, 正の固有値のみ (実験側)
#   行列 C, D の構成はパッケージ (guidedPLS.R の sumcor ブロック) と同一:
#     Yc = Y の行中心化, Xc = X の行中心化
#     C12 = Xc1^T Yc1 Yc2^T Xc2 / (n1 n2)
#     D11 = Xc1^T Xc1 / n1 + lambda I,  D22 = Xc2^T Xc2 / n2 + lambda I
#     [0 C12; C12^T 0] w = rho [D11 0; 0 D22] w
#   この問題の固有値は ±rho_j の対で現れ、−rho_j の固有ベクトルは (w1, −w2)。
#   パッケージは |rho| の上位 k 個を取るため、k 成分に独立な方向は ceil(k/2)
#   個しか含まれず、対の片方はモダリティ間で符号が反転する。
#   ここでは rho > 0 の上位 k 個だけを取る。解法は等価な白色化 SVD:
#     D11^{-1/2} C12 D22^{-1/2} = P diag(rho) Q^T,  w1 = D11^{-1/2} p, w2 = D22^{-1/2} q
#   loading はパッケージと同じくブロックごとに単位ノルムへ正規化する。
# -------------------------------------------------------------------------
fit_gcca_pos <- function(X1, X2, Y1, Y2, k, lambda = 1e-6) {
  Y1c <- Y1 - rowMeans(Y1); Y2c <- Y2 - rowMeans(Y2)
  X1c <- X1 - rowMeans(X1); X2c <- X2 - rowMeans(X2)
  n1 <- nrow(X1); n2 <- nrow(X2); p1 <- ncol(X1); p2 <- ncol(X2)
  F1 <- crossprod(X1c, Y1c) / n1               # p1 × K
  F2 <- crossprod(X2c, Y2c) / n2               # p2 × K   (C12 = F1 F2^T)
  inv_sqrt <- function(D) {
    e <- eigen(D, symmetric = TRUE)
    e$vectors %*% (t(e$vectors) / sqrt(pmax(e$values, .Machine$double.eps)))
  }
  R1 <- inv_sqrt(crossprod(X1c) / n1 + lambda * diag(p1))
  R2 <- inv_sqrt(crossprod(X2c) / n2 + lambda * diag(p2))
  sv <- svd((R1 %*% F1) %*% t(R2 %*% F2))
  w1 <- R1 %*% sv$u[, seq_len(k), drop = FALSE]
  w2 <- R2 %*% sv$v[, seq_len(k), drop = FALSE]
  w1 <- sweep(w1, 2, sqrt(colSums(w1^2)), "/")
  w2 <- sweep(w2, 2, sqrt(colSums(w2^2)), "/")
  s1 <- X1 %*% w1; s2 <- X2 %*% w2             # パッケージと同じく生の X を射影
  list(s1 = s1, s2 = s2, d = sv$d, k = k, trunc = .trunc_cols(s1, s2),
       w1 = w1, w2 = w2)
}

# -------------------------------------------------------------------------
# paired 2-block PLS (既存 src/run_pls_paired.R と同一の計算)
# -------------------------------------------------------------------------
fit_pls_paired <- function(X1p, X2p, k) {
  X1c <- scale(X1p, center = TRUE, scale = FALSE)
  X2c <- scale(X2p, center = TRUE, scale = FALSE)
  sv <- svd(crossprod(X1c, X2c), nu = k, nv = k)
  s1 <- X1c %*% sv$u; s2 <- X2c %*% sv$v
  list(s1 = s1, s2 = s2, d = sv$d, k = k, trunc = .trunc_cols(s1, s2),
       w1 = sv$u, w2 = sv$v)
}

# -------------------------------------------------------------------------
# 手法名 → fit のディスパッチ
#   gpls | gpls_sqrt | gpls_mean | gpls_replica | aggpca | aggpca_ls
#   gcca | gcca_pos | gcca_pos_l<lambda>
# -------------------------------------------------------------------------
fit_method <- function(method, X1, X2, Y1, Y2, k, cca_lambda = 1e-6) {
  if (method == "gpls")         return(fit_gpls(X1, X2, Y1, Y2, k))
  if (method == "gpls_replica") return(fit_gpls_core(X1, X2, Y1, Y2, k, "none"))
  if (method == "gpls_sqrt")    return(fit_gpls_core(X1, X2, Y1, Y2, k, "sqrt"))
  if (method == "gpls_mean")    return(fit_gpls_core(X1, X2, Y1, Y2, k, "mean"))
  if (method == "aggpca")       return(fit_aggpca(X1, X2, Y1, Y2, k, "unit"))
  if (method == "aggpca_ls")    return(fit_aggpca(X1, X2, Y1, Y2, k, "ls"))
  if (method == "gcca")         return(fit_gcca_pkg(X1, X2, Y1, Y2, k, cca_lambda))
  if (method == "gcca_pos")     return(fit_gcca_pos(X1, X2, Y1, Y2, k, cca_lambda))
  if (grepl("^gcca_pos_l", method))
    return(fit_gcca_pos(X1, X2, Y1, Y2, k, as.numeric(sub("^gcca_pos_l", "", method))))
  stop("unknown method: ", method)
}
