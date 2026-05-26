# =============================================================================
# Figure 2 generator (A: latent scatters / B: metric bars / C: noise sweep)
# =============================================================================
# Usage: Rscript src/plot_figure2.R \
#   <agg_metrics_csv> <sim_root> <out_dir> <suppl_dir>
#
# - <agg_metrics_csv>: 全 (regime, noise, quality, seed, condition) を縦持ち
# - <sim_root>      : output/{regime}/sim/ の親 (Fig 2A 用に1 つの代表 sim を読む)
# - <out_dir>       : plot/Figures/main/{regime}/
# - <suppl_dir>     : plot/Figures/supplementary/{regime}/  (summary table の出力先)
# =============================================================================

suppressPackageStartupMessages({
  library(ggplot2)
})

args      <- commandArgs(trailingOnly = TRUE)
agg_csv   <- args[1]
sim_root  <- args[2]
out_dir   <- args[3]
suppl_dir <- args[4]

dir.create(out_dir,   recursive = TRUE, showWarnings = FALSE)
dir.create(suppl_dir, recursive = TRUE, showWarnings = FALSE)

df <- read.csv(agg_csv, stringsAsFactors = FALSE)
cat(sprintf("Loaded %d metric rows from %s\n", nrow(df), agg_csv))
cat(sprintf("conditions: %s\n", paste(unique(df$condition), collapse = ", ")))

cond_order <- c("pls_paired", "guidedpls_correct",
                "guidedpls_partial", "guidedpls_random")

# =====================================================================
# Fig 2A: cross-modal alignment in latent space
#   X1 と X2 を同じ panel に重ね描き、同色 = 同じ真クラス。
#   各クラスについて X1 重心 ⇄ X2 重心 を線で結び、alignment のズレを可視化。
# =====================================================================
rep_sim_dirs <- list.dirs(sim_root, recursive = FALSE)
# noise の数値が最大のディレクトリを「汚いデータでの救出」描画用に選ぶ
parse_noise <- function(p) {
  m <- regmatches(p, regexpr("noise([0-9.]+)", p))
  if (length(m) == 0) return(NA_real_)
  as.numeric(sub("noise", "", m))
}
if (length(rep_sim_dirs) > 0) {
  ns <- sapply(rep_sim_dirs, parse_noise)
  rep_sim <- rep_sim_dirs[which.max(ns)]
  cat(sprintf("Fig 2A representative: %s\n", basename(rep_sim)))

  labels_for <- function(cond) {
    if (cond == "pls_paired") {
      z <- read.csv(file.path(rep_sim, "labels_paired.csv"))$class
      list(z1 = z, z2 = z)
    } else {
      list(
        z1 = read.csv(file.path(rep_sim, "labels_1.csv"))$class,
        z2 = read.csv(file.path(rep_sim, "labels_2.csv"))$class
      )
    }
  }

  score_root <- file.path(dirname(rep_sim), "..", "analysis",
                          basename(rep_sim))
  long_list <- list()
  for (cond in cond_order) {
    fp1 <- file.path(score_root, cond, "scoreX1.csv")
    fp2 <- file.path(score_root, cond, "scoreX2.csv")
    if (!file.exists(fp1) || !file.exists(fp2)) next
    s1 <- read.csv(fp1); s2 <- read.csv(fp2)
    if (ncol(s1) < 2 || ncol(s2) < 2) next
    zs <- labels_for(cond)
    long_list[[cond]] <- rbind(
      data.frame(LV1 = s1[, 1], LV2 = s1[, 2],
                 class = factor(zs$z1), modality = "X1",
                 condition = cond, stringsAsFactors = FALSE),
      data.frame(LV1 = s2[, 1], LV2 = s2[, 2],
                 class = factor(zs$z2), modality = "X2",
                 condition = cond, stringsAsFactors = FALSE)
    )
  }
  if (length(long_list) > 0) {
    long_df <- do.call(rbind, long_list)
    long_df$condition <- factor(long_df$condition,
                                levels = intersect(cond_order, names(long_list)))

    # クラス重心 (condition × class × modality)
    cen <- aggregate(cbind(LV1, LV2) ~ condition + class + modality,
                     data = long_df, FUN = mean)
    cen_x1 <- subset(cen, modality == "X1",
                     select = c(condition, class, LV1, LV2))
    cen_x2 <- subset(cen, modality == "X2",
                     select = c(condition, class, LV1, LV2))
    names(cen_x1)[3:4] <- c("LV1_X1", "LV2_X1")
    names(cen_x2)[3:4] <- c("LV1_X2", "LV2_X2")
    segs <- merge(cen_x1, cen_x2, by = c("condition", "class"))

    # X1→X2 のズレの大きさをパネル毎にラベル化 (cross-modal alignment の指標)
    seg_len <- sqrt((segs$LV1_X1 - segs$LV1_X2)^2 +
                    (segs$LV2_X1 - segs$LV2_X2)^2)
    seg_summary <- aggregate(seg_len ~ condition,
                             data = data.frame(condition = segs$condition,
                                               seg_len = seg_len),
                             FUN = mean)
    seg_summary$label <- sprintf("mean ||X1-X2 centroid|| = %.2f",
                                 seg_summary$seg_len)

    n_panel <- nlevels(long_df$condition)
    p_2a <- ggplot(long_df,
                   aes(LV1, LV2, color = class, shape = modality)) +
      geom_point(size = 1.4, alpha = 0.7) +
      # X1 → X2 の重心を結ぶ黒矢印 (alignment のズレを可視化)
      geom_segment(data = segs,
                   aes(x = LV1_X1, y = LV2_X1,
                       xend = LV1_X2, yend = LV2_X2),
                   inherit.aes = FALSE, color = "black",
                   linewidth = 0.6,
                   arrow = arrow(length = unit(0.14, "cm"),
                                 type = "closed")) +
      # 各 modality の class 重心を大きなマーカーで強調
      geom_point(data = cen,
                 aes(LV1, LV2, color = class, shape = modality),
                 size = 3.5, stroke = 1.1, fill = "white") +
      facet_wrap(~ condition, nrow = 1, scales = "free") +
      scale_shape_manual(values = c(X1 = 21, X2 = 24)) +
      scale_color_brewer(palette = "Set2") +    # class は pastel 系
      theme_bw(base_size = 9) +
      theme(strip.text = element_text(face = "bold"),
            legend.position = "bottom",
            legend.box = "horizontal")
    # パネル内に「重心距離の平均」を annotation
    p_2a <- p_2a +
      geom_text(data = seg_summary,
                aes(x = -Inf, y = Inf, label = label),
                hjust = -0.05, vjust = 1.5, size = 2.6,
                inherit.aes = FALSE)
    ggsave(file.path(out_dir, "Fig2A_latent_scatter.png"),
           p_2a, width = 3 * n_panel, height = 3.5, dpi = 200)
    ggsave(file.path(out_dir, "Fig2A_latent_scatter.pdf"),
           p_2a, width = 3 * n_panel, height = 3.5)
  }
}

# =====================================================================
# Fig 2B: ARI / NMI / kNN-transfer の condition 別 bar
# =====================================================================
metrics_2b <- c("ARI_X1", "NMI_X1", "knn_acc_mean")
df_2b <- subset(df, metric %in% metrics_2b)
if (nrow(df_2b) > 0) {
  agg <- aggregate(value ~ condition + metric, data = df_2b,
                   FUN = function(v) c(mean = mean(v), sd = sd(v)))
  agg <- do.call(data.frame, agg)
  names(agg)[3:4] <- c("mean", "sd")
  agg$sd[is.na(agg$sd)] <- 0
  agg$condition <- factor(agg$condition,
                          levels = intersect(cond_order, unique(agg$condition)))
  p_2b <- ggplot(agg, aes(condition, mean, fill = condition)) +
    geom_col() +
    geom_errorbar(aes(ymin = mean - sd, ymax = mean + sd), width = 0.3) +
    facet_wrap(~ metric, scales = "free_y") +
    scale_fill_brewer(palette = "Dark2") +     # method は dark/saturated 系
    theme_bw(base_size = 10) +
    theme(axis.text.x = element_text(angle = 30, hjust = 1),
          legend.position = "none") +
    labs(x = NULL, y = "score")
  ggsave(file.path(out_dir, "Fig2B_metric_bars.png"),
         p_2b, width = 10, height = 4, dpi = 200)
  ggsave(file.path(out_dir, "Fig2B_metric_bars.pdf"),
         p_2b, width = 10, height = 4)
}

# =====================================================================
# Fig 2C: noise level に対する performance 推移 (knn_acc_mean)
# =====================================================================
if ("noise_level" %in% names(df)) {
  df_2c <- subset(df, metric == "knn_acc_mean")
  if (length(unique(df_2c$noise_level)) > 1) {
    agg <- aggregate(value ~ condition + noise_level, data = df_2c,
                     FUN = function(v) c(mean = mean(v), sd = sd(v)))
    agg <- do.call(data.frame, agg)
    names(agg)[3:4] <- c("mean", "sd")
    agg$sd[is.na(agg$sd)] <- 0
    agg$condition <- factor(agg$condition,
                            levels = intersect(cond_order, unique(agg$condition)))
    p_2c <- ggplot(agg, aes(noise_level, mean, color = condition,
                            group = condition)) +
      geom_line() + geom_point() +
      geom_errorbar(aes(ymin = mean - sd, ymax = mean + sd), width = 0.05) +
      scale_color_brewer(palette = "Dark2") +   # method は dark/saturated 系
      theme_bw(base_size = 10) +
      labs(x = "noise level",
           y = "kNN transfer accuracy (mean of two directions)")
    ggsave(file.path(out_dir, "Fig2C_noise_sweep.png"),
           p_2c, width = 6, height = 4, dpi = 200)
    ggsave(file.path(out_dir, "Fig2C_noise_sweep.pdf"),
           p_2c, width = 6, height = 4)
  }
}

# summary table は supplementary 側へ
write.csv(df, file.path(suppl_dir, "Fig2_summary_table.csv"), row.names = FALSE)
cat(sprintf("Fig 2 panels written to: %s\n", normalizePath(out_dir)))
cat(sprintf("Summary table written to: %s\n", normalizePath(suppl_dir)))
