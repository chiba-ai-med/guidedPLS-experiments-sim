# =============================================================================
# 評価: ARI / NMI (k-means) / cross-modal kNN label transfer / macro-F1 /
#       per-class accuracy / 成分ごとの情報量
#
# 既存 src/evaluate.R と同じ定義:
#   - k-means: centers = 真のクラス数, nstart = 20, iter.max = 100
#   - kNN label transfer: k = eval_knn_k (=5), Euclid, 多数決,
#     X1→X2 と X2→X1 の両方向を計算し、平均も報告
# 既存との違い: k-means の直前に set.seed(seed) を置き、評価も再現可能にした。
#
# 評価には truth (ground-truth) のみを使い、手法に渡した metadata は使わない。
# =============================================================================
# Usage: Rscript src/revision/evaluate_revision.R \
#   <sim.rds> <scores.rds> <knn_k> <out_metrics.tsv> <out_perclass.tsv> <out_components.tsv> [k_rules]
#
# k_rules (既定 "Km1,K"): 評価する潜在次元数の規則。v1.3.1 の再計算 (workflow/
# revision_v131.smk) は "Km1" だけを渡す。その場合、k_rule = "K" の全成分を使う
# 成分ごとの診断は計算せず、<out_components.tsv> も書かない。
# =============================================================================

suppressPackageStartupMessages(library(RANN))
args   <- commandArgs(trailingOnly = TRUE)
sim_f  <- args[1]; sc_f <- args[2]; knn_k <- as.integer(args[3])
out_m  <- args[4]; out_pc <- args[5]; out_cp <- args[6]
k_rules <- if (length(args) >= 7) strsplit(args[7], ",")[[1]] else c("Km1", "K")
stopifnot(all(k_rules %in% c("Km1", "K")))

this_dir <- dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)))
source(file.path(this_dir, "common.R"))

sim <- readRDS(sim_f); scores <- readRDS(sc_f)
id  <- sim$params[c("exp", "scenario", "noise", "seed")]
seed <- as.integer(id$seed)
cat(sprintf("=== evaluate (%s / %s noise=%s seed=%s) ===\n",
            id$exp, id$scenario, id$noise, id$seed))

m_rows <- list(); pc_rows <- list(); cp_rows <- list()
idcols <- function(variant, K_meta, method)
  data.frame(exp = id$exp, scenario = id$scenario, noise = id$noise, seed = id$seed,
             variant = variant, K_meta = K_meta, method = method,
             stringsAsFactors = FALSE)

for (variant in names(scores)) {
  paired <- identical(variant, "paired")
  K_meta <- if (paired) NA else sim$meta[[variant]]$K
  for (method in names(scores[[variant]])) {
    for (k_rule in k_rules) {
      s <- scores[[variant]][[method]][[k_rule]]
      s1 <- s$s1; s2 <- s$s2
      ok <- all(is.finite(s1)) && all(is.finite(s2))
      for (lv in names(sim$truth)) {
        if (paired) { z1 <- sim$paired$z; z2 <- sim$paired$z
                      H1 <- sim$paired$H; H2 <- sim$paired$H
        } else      { z1 <- sim$truth[[lv]]$z1; z2 <- sim$truth[[lv]]$z2
                      H1 <- sim$H1; H2 <- sim$H2 }
        Kt <- sim$truth[[lv]]$K
        if (ok) {
          set.seed(seed); c1 <- cluster_assess(s1, z1, Kt)
          set.seed(seed); c2 <- cluster_assess(s2, z2, Kt)
          p12 <- knn_predict(s1, s2, z1, knn_k)        # X1 を参照に X2 を予測
          p21 <- knn_predict(s2, s1, z2, knn_k)        # X2 を参照に X1 を予測
          st12 <- per_class_stats(p12, z2); st21 <- per_class_stats(p21, z1)
          a12 <- mean(p12 == as.character(z2)); a21 <- mean(p21 == as.character(z1))
          vals <- c(ARI_X1 = c1$ARI, ARI_X2 = c2$ARI, ARI_mean = (c1$ARI + c2$ARI) / 2,
                    NMI_X1 = c1$NMI, NMI_X2 = c2$NMI, NMI_mean = (c1$NMI + c2$NMI) / 2,
                    knn_acc_1to2 = a12, knn_acc_2to1 = a21, knn_acc_mean = (a12 + a21) / 2,
                    macroF1_1to2 = mean(st12$f1), macroF1_2to1 = mean(st21$f1),
                    macroF1_mean = (mean(st12$f1) + mean(st21$f1)) / 2,
                    balanced_acc_mean = (mean(st12$recall) + mean(st21$recall)) / 2,
                    latent_cor_X1 = latent_cor(s1, H1), latent_cor_X2 = latent_cor(s2, H2))
          # per-class: 参照側 (source) のクラスサイズも記録
          n1 <- table(factor(z1, levels = sort(unique(c(z1, z2)))))
          n2 <- table(factor(z2, levels = names(n1)))
          st12$direction <- "1to2"; st12$n_source <- as.integer(n1[st12$class])
          st21$direction <- "2to1"; st21$n_source <- as.integer(n2[st21$class])
          pc_rows[[length(pc_rows) + 1]] <- cbind(
            idcols(variant, K_meta, method), k_rule = k_rule, k_used = ncol(s1),
            truth_level = lv, rbind(st12, st21))
        } else {
          vals <- c(ARI_mean = NA_real_, NMI_mean = NA_real_, knn_acc_mean = NA_real_)
        }
        m_rows[[length(m_rows) + 1]] <- cbind(
          idcols(variant, K_meta, method), k_rule = k_rule, k_used = ncol(s1),
          truth_level = lv, metric = names(vals), value = as.numeric(vals))
      }
    }
    # ---- 成分ごとの情報量 (k_rule = K の全成分, 最も細かい truth) ----------
    if (!("K" %in% k_rules)) next
    s <- scores[[variant]][[method]][["K"]]
    lv <- names(sim$truth)[length(sim$truth)]
    if (paired) { z1 <- sim$paired$z; z2 <- z1 } else {
      z1 <- sim$truth[[lv]]$z1; z2 <- sim$truth[[lv]]$z2 }
    if (all(is.finite(s$s1)) && all(is.finite(s$s2))) {
      cls <- sort(unique(c(z1, z2)))
      cen <- function(sc, z) sapply(seq_len(ncol(sc)), function(j)
        tapply(sc[, j], factor(z, levels = cls), mean))
      c1 <- cen(s$s1, z1); c2 <- cen(s$s2, z2)
      cp_rows[[length(cp_rows) + 1]] <- cbind(
        idcols(variant, K_meta, method), truth_level = lv, comp = seq_len(ncol(s$s1)),
        eta2_X1 = sapply(seq_len(ncol(s$s1)), function(j) eta2(s$s1[, j], z1)),
        eta2_X2 = sapply(seq_len(ncol(s$s2)), function(j) eta2(s$s2[, j], z2)),
        # クラス重心スコアのモダリティ間相関 (負 = 符号が反転して対応)
        centroid_cor = sapply(seq_len(ncol(c1)), function(j)
          suppressWarnings(cor(c1[, j], c2[, j], use = "complete.obs"))))
    }
  }
}

write_tsv(do.call(rbind, m_rows), out_m)
write_tsv(do.call(rbind, pc_rows), out_pc)
if ("K" %in% k_rules) write_tsv(do.call(rbind, cp_rows), out_cp)
cat("Done.\n")
