# =============================================================================
# Figure 2 generator (A: latent scatters / B: metric bars / C: noise sweep)
# Legends を別ファイル (Fig2_legend_*.{png,pdf}) に分離
# =============================================================================

suppressPackageStartupMessages({
  library(ggplot2)
  library(cowplot)
  library(grid)
})

args      <- commandArgs(trailingOnly = TRUE)
agg_csv   <- args[1]
sim_root  <- args[2]
out_dir   <- args[3]
suppl_dir <- args[4]
# guided-PLS のスコアの場所 (v1.3.1 の再計算結果)。省略時は従来どおり output/analysis/。
guided_root <- if (length(args) >= 5) args[5] else NULL

dir.create(out_dir,   recursive = TRUE, showWarnings = FALSE)
dir.create(suppl_dir, recursive = TRUE, showWarnings = FALSE)

df <- read.csv(agg_csv, stringsAsFactors = FALSE)
cond_order <- c("pls_paired", "guidedpls_correct",
                "guidedpls_partial", "guidedpls_random")
class_levels <- as.character(sort(unique(c(1, 2, 3, 4, 5))))

# ============================================================
# サイズ / 透明背景の共通設定
# ============================================================
BASE   <- 30          # base_size
SZ_AX_TITLE <- 34
SZ_AX_TEXT  <- 28
SZ_STRIP    <- 34
SZ_LEG_TEXT <- 30
SZ_ANNO     <- 9

transparent_bg <- theme(
  plot.background      = element_rect(fill = "transparent", color = NA),
  panel.background     = element_rect(fill = "transparent", color = NA),
  legend.background    = element_rect(fill = "transparent", color = NA),
  legend.box.background = element_rect(fill = "transparent", color = NA),
  legend.key           = element_rect(fill = "transparent", color = NA)
)

# legend grob を transparent PNG/PDF に保存
save_legend <- function(grob, fname_base, w, h, dpi = 200) {
  png(paste0(fname_base, ".png"),
      width = w * dpi, height = h * dpi, res = dpi, bg = "transparent")
  grid.draw(grob); dev.off()
  pdf(paste0(fname_base, ".pdf"),
      width = w, height = h, bg = "transparent")
  grid.draw(grob); dev.off()
}

# ============================================================
# Fig 2A: cross-modal alignment in latent space
# ============================================================
rep_sim_dirs <- list.dirs(sim_root, recursive = FALSE)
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
    root_c <- if (!is.null(guided_root) && grepl("^guidedpls_", cond))
      file.path(guided_root, basename(rep_sim)) else score_root
    fp1 <- file.path(root_c, cond, "scoreX1.csv")
    fp2 <- file.path(root_c, cond, "scoreX2.csv")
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

    cen <- aggregate(cbind(LV1, LV2) ~ condition + class + modality,
                     data = long_df, FUN = mean)
    cen_x1 <- subset(cen, modality == "X1",
                     select = c(condition, class, LV1, LV2))
    cen_x2 <- subset(cen, modality == "X2",
                     select = c(condition, class, LV1, LV2))
    names(cen_x1)[3:4] <- c("LV1_X1", "LV2_X1")
    names(cen_x2)[3:4] <- c("LV1_X2", "LV2_X2")
    segs <- merge(cen_x1, cen_x2, by = c("condition", "class"))

    seg_len <- sqrt((segs$LV1_X1 - segs$LV1_X2)^2 +
                    (segs$LV2_X1 - segs$LV2_X2)^2)
    seg_summary <- aggregate(seg_len ~ condition,
                             data = data.frame(condition = segs$condition,
                                               seg_len = seg_len),
                             FUN = mean)
    seg_summary$label <- sprintf("mean ||X1-X2 centroid|| = %.2f",
                                 seg_summary$seg_len)

    n_panel <- nlevels(long_df$condition)
    # --- 本体 (legend なし) ---
    p_2a <- ggplot(long_df,
                   aes(LV1, LV2, color = class, shape = modality)) +
      geom_point(size = 2.8, alpha = 0.7) +
      geom_segment(data = segs,
                   aes(x = LV1_X1, y = LV2_X1,
                       xend = LV1_X2, yend = LV2_X2),
                   inherit.aes = FALSE, color = "black",
                   linewidth = 1.2,
                   arrow = arrow(length = unit(0.35, "cm"),
                                 type = "closed")) +
      geom_point(data = cen,
                 aes(LV1, LV2, color = class, shape = modality),
                 size = 7.5, stroke = 2.2, fill = "white") +
      geom_text(data = seg_summary,
                aes(x = -Inf, y = Inf, label = label),
                hjust = -0.05, vjust = 1.5, size = SZ_ANNO,
                inherit.aes = FALSE) +
      facet_wrap(~ condition, nrow = 1, scales = "free") +
      scale_shape_manual(values = c(X1 = 21, X2 = 24)) +
      scale_color_brewer(palette = "Set2") +
      theme_bw(base_size = BASE) +
      theme(strip.text   = element_text(face = "bold", size = SZ_STRIP),
            axis.title   = element_text(size = SZ_AX_TITLE),
            axis.text    = element_text(size = SZ_AX_TEXT),
            legend.position = "none") +
      transparent_bg
    ggsave(file.path(out_dir, "Fig2A_latent_scatter.png"),
           p_2a, width = 7 * n_panel, height = 9, dpi = 200, bg = "transparent")
    ggsave(file.path(out_dir, "Fig2A_latent_scatter.pdf"),
           p_2a, width = 7 * n_panel, height = 9, bg = "transparent")

    # --- Fig 2A 用 legend (class + modality) を別ファイル化 ---
    leg_df <- long_df  # 同じ aesthetics
    p_leg_a <- ggplot(leg_df, aes(LV1, LV2, color = class, shape = modality)) +
      geom_point(size = 8) +
      scale_shape_manual(values = c(X1 = 21, X2 = 24)) +
      scale_color_brewer(palette = "Set2") +
      guides(color = guide_legend(nrow = 1, order = 1,
                                  override.aes = list(size = 8)),
             shape = guide_legend(nrow = 1, order = 2,
                                  override.aes = list(size = 8))) +
      theme_void(base_size = BASE) +
      theme(legend.position = "bottom",
            legend.direction = "horizontal",
            legend.text  = element_text(size = SZ_LEG_TEXT),
            legend.title = element_text(size = SZ_LEG_TEXT,
                                        face = "bold"),
            legend.spacing.x = unit(0.3, "cm"),
            legend.key.size = unit(1.2, "cm")) +
      transparent_bg
    leg_a <- cowplot::get_legend(p_leg_a)
    save_legend(leg_a, file.path(out_dir, "Fig2A_legend"), w = 20, h = 1.7)
  }
}

# ============================================================
# Fig 2B: ARI / NMI / kNN-transfer の condition 別 bar (legend なし)
# ============================================================
metrics_2b <- c("ARI_X1", "NMI_X1", "knn_acc_mean")
metric_labels <- c(ARI_X1 = "ARI", NMI_X1 = "NMI", knn_acc_mean = "kNN accuracy")
df_2b <- subset(df, metric %in% metrics_2b)
if (nrow(df_2b) > 0) {
  agg <- aggregate(value ~ condition + metric, data = df_2b,
                   FUN = function(v) c(mean = mean(v), sd = sd(v)))
  agg <- do.call(data.frame, agg)
  names(agg)[3:4] <- c("mean", "sd")
  agg$sd[is.na(agg$sd)] <- 0
  agg$condition <- factor(agg$condition,
                          levels = intersect(cond_order, unique(agg$condition)))
  agg$metric <- factor(agg$metric, levels = c("ARI_X1", "knn_acc_mean", "NMI_X1"))

  p_2b <- ggplot(agg, aes(condition, mean, fill = condition)) +
    geom_col() +
    geom_errorbar(aes(ymin = mean - sd, ymax = mean + sd), width = 0.3,
                  linewidth = 0.9) +
    facet_wrap(~ metric, scales = "free_y",
               labeller = as_labeller(metric_labels)) +
    scale_fill_brewer(palette = "Dark2") +
    theme_bw(base_size = BASE) +
    theme(strip.text   = element_text(face = "bold", size = SZ_STRIP),
          axis.title.x = element_blank(),
          axis.text.x  = element_blank(),
          axis.ticks.x = element_blank(),
          axis.title.y = element_text(size = SZ_AX_TITLE),
          axis.text.y  = element_text(size = SZ_AX_TEXT),
          legend.position = "none") +
    transparent_bg +
    labs(y = "score")
  ggsave(file.path(out_dir, "Fig2B_metric_bars.png"),
         p_2b, width = 24, height = 9, dpi = 200, bg = "transparent")
  ggsave(file.path(out_dir, "Fig2B_metric_bars.pdf"),
         p_2b, width = 24, height = 9, bg = "transparent")
}

# ============================================================
# Fig 2C: noise level に対する performance 推移 (legend なし)
# ============================================================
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
      geom_line(linewidth = 1.4) +
      geom_point(size = 4.5) +
      geom_errorbar(aes(ymin = mean - sd, ymax = mean + sd),
                    width = 0.04, linewidth = 0.9) +
      scale_color_brewer(palette = "Dark2") +
      theme_bw(base_size = BASE) +
      theme(axis.title  = element_text(size = SZ_AX_TITLE),
            axis.text   = element_text(size = SZ_AX_TEXT),
            legend.position = "none") +
      transparent_bg +
      labs(x = "noise level", y = "kNN accuracy")
    ggsave(file.path(out_dir, "Fig2C_noise_sweep.png"),
           p_2c, width = 14, height = 9, dpi = 200, bg = "transparent")
    ggsave(file.path(out_dir, "Fig2C_noise_sweep.pdf"),
           p_2c, width = 14, height = 9, bg = "transparent")
  }
}

# ============================================================
# Fig 2B/2C 共通の method legend を別ファイルに
# (色 = condition、horizontal、transparent)
# ============================================================
d_leg <- data.frame(condition = factor(cond_order, levels = cond_order),
                    x = seq_along(cond_order), y = 1)
p_leg_bc <- ggplot(d_leg, aes(x, y, color = condition, group = 1)) +
  geom_line(linewidth = 1.6) +
  geom_point(size = 7) +
  scale_color_brewer(palette = "Dark2") +
  guides(color = guide_legend(nrow = 1,
                              override.aes = list(linewidth = 1.6, size = 7))) +
  theme_void(base_size = BASE) +
  theme(legend.position  = "bottom",
        legend.direction = "horizontal",
        legend.text   = element_text(size = SZ_LEG_TEXT),
        legend.title  = element_blank(),
        legend.spacing.x = unit(0.4, "cm"),
        legend.key.size  = unit(1.4, "cm")) +
  transparent_bg
leg_bc <- cowplot::get_legend(p_leg_bc)
save_legend(leg_bc, file.path(out_dir, "Fig2_legend_methods"), w = 24, h = 1.7)

write.csv(df, file.path(suppl_dir, "Fig2_summary_table.csv"), row.names = FALSE)
cat(sprintf("Fig 2 panels & legends written to: %s\n", normalizePath(out_dir)))
cat(sprintf("Summary table written to:        %s\n", normalizePath(suppl_dir)))
