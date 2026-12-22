# =============================================================================
# Revision figures (PDF + PNG)
#   FigR1_granularity         : metadata の粒度 (A1) と cross-association 行列のランク
#   FigR2_imbalance           : クラスサイズ不均衡 × 正規化 (B/C) と per-class accuracy
#   FigR3_metadata_quality    : metadata 誤ラベル率への依存性 (D)
#   FigR4_cost                : 計算時間とピークメモリ (E)
#   FigS_*                    : 全ノイズ水準, A2
# 誤差棒はすべて seed 間の 95% 信頼区間。主図の潜在次元は k = min(k_max, K−1)。
#
# mode:
#   paper     : 掲載用。Metadata-guided CCA を含めない (既定)
#   with_gcca : guided-CCA を含む版 (改訂論文には使わない保存用)。<cca_tab_dir> の
#               guided-CCA の表を掲載用の表に結合して描く。FigS_cca_lambda も出力
# =============================================================================
# Usage: Rscript src/revision/plot_revision.R <tab_dir> <raw_dir> <out_dir> [mode] [cca_tab_dir]
# =============================================================================

suppressPackageStartupMessages({ library(ggplot2); library(patchwork); library(data.table) })
args <- commandArgs(trailingOnly = TRUE)
tab_dir <- args[1]; raw_dir <- args[2]; out_dir <- args[3]
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
mode <- if (length(args) >= 4) args[4] else "paper"
stopifnot(mode %in% c("paper", "with_gcca"))
WITH_CCA <- mode == "with_gcca"
cca_tab_dir <- if (WITH_CCA) args[5] else NULL
rd <- function(f) {
  d <- fread(file.path(tab_dir, f), sep = "\t")
  if (WITH_CCA && "method" %in% names(d))
    d <- rbind(d, fread(file.path(cca_tab_dir, f), sep = "\t"), use.names = TRUE)
  d
}
cca_ms <- function(ms) if (WITH_CCA) ms else ms[!grepl("^gcca", ms)]

# ---- 手法の表示名・色・形 (色は手法に固定。図によって変えない) ------------------
M_LAB <- c(gpls = "guided-PLS", gpls_sqrt = "guided-PLS, sqrt-normalised",
           gpls_mean = "guided-PLS, mean-normalised",
           aggpca = "Aggregated PCA", aggpca_ls = "Aggregated PCA (LS projection)",
           gcca = "guided-CCA (package)", gcca_pos = "guided-CCA (positive eigenvalues)")
M_COL <- c(gpls = "#257de0", gpls_sqrt = "#6a4ce2", gpls_mean = "#00b894",
           aggpca = "#f47230", aggpca_ls = "#f2a600",
           gcca = "#ee7fac", gcca_pos = "#008a17")
M_SHP <- c(gpls = 16, gpls_sqrt = 15, gpls_mean = 17, aggpca = 18, aggpca_ls = 25,
           gcca = 4, gcca_pos = 8)
INK <- "#191919"; INK2 <- "#666666"; GRID <- "#e6e6e6"

theme_rev <- theme_bw(base_size = 10) + theme(
  panel.grid.minor = element_blank(), panel.grid.major = element_line(colour = GRID, linewidth = 0.3),
  panel.border = element_rect(colour = INK2, linewidth = 0.4),
  strip.background = element_blank(), strip.text = element_text(colour = INK, face = "bold"),
  axis.text = element_text(colour = INK2), axis.title = element_text(colour = INK),
  legend.position = "bottom", legend.title = element_blank(),
  legend.key.height = unit(4, "mm"), legend.text = element_text(size = 8),
  legend.margin = margin(0, 0, 0, 0), plot.title = element_text(size = 9, face = "bold"),
  plot.tag = element_text(face = "bold"))
sc_method <- function(ms) list(
  scale_colour_manual(values = M_COL[ms], labels = M_LAB[ms], breaks = ms),
  scale_fill_manual(values = M_COL[ms], labels = M_LAB[ms], breaks = ms),
  scale_shape_manual(values = M_SHP[ms], labels = M_LAB[ms], breaks = ms),
  guides(colour = guide_legend(nrow = 2, byrow = TRUE)))
save_fig <- function(p, name, w, h) {
  ggsave(file.path(out_dir, paste0(name, ".pdf")), p, width = w, height = h, units = "mm")
  ggsave(file.path(out_dir, paste0(name, ".png")), p, width = w, height = h, units = "mm",
         dpi = 300, bg = "white")
  cat("wrote", name, "\n")
}
METRIC_LAB <- c(knn_acc_mean = "kNN label-transfer accuracy", ARI_mean = "ARI",
                NMI_mean = "NMI", macroF1_mean = "Macro-F1")

S <- rd("summary.tsv")
S[, method_f := factor(method, levels = names(M_LAB))]
line_ci <- function(d, x, ms, xlab, ylab, dodge = 0) {
  pdg <- position_dodge(width = dodge)
  ggplot(d, aes(.data[[x]], mean, colour = method, shape = method, fill = method, group = method)) +
    geom_line(linewidth = 0.6, position = pdg) +
    geom_errorbar(aes(ymin = ci_lo, ymax = ci_hi), width = 0, linewidth = 0.5, position = pdg) +
    geom_point(size = 2, position = pdg) + sc_method(ms) + labs(x = xlab, y = ylab) + theme_rev
}

# =============================================================================
# FigR1: metadata granularity
# =============================================================================
ms1 <- cca_ms(c("gpls", "aggpca", "aggpca_ls", "gcca", "gcca_pos"))
g <- S[exp == "gran_fixed" & k_rule == "Km1" & method %in% ms1]
g[, K := factor(K_meta)]
pan <- function(nz, lv, met, title) {
  line_ci(g[noise == nz & truth_level == lv & metric == met], "K", ms1,
          "Metadata categories (K)", METRIC_LAB[[met]], dodge = 0.25) +
    coord_cartesian(ylim = c(0, 1)) + ggtitle(title)
}
p_a <- pan(0.8, "L20", "knn_acc_mean", "Truth: 20 fine classes")
p_b <- pan(0.8, "L20", "ARI_mean", "Truth: 20 fine classes")
p_c <- pan(0.8, "L5", "knn_acc_mean", "Truth: 5 coarse classes")

SP <- rd("spectrum_summary.tsv"); RK <- rd("rank_summary.tsv")
sp <- SP[exp == "gran_fixed" & method == "gpls" & noise == 0.8]
sp[, K := factor(K_meta)]; sp[, d_plot := pmax(d_rel_mean, 1e-16)]
K_COL <- c("3" = "#9cc3f2", "5" = "#5c9fe8", "10" = "#257de0", "20" = "#12447f")
p_d <- ggplot(sp, aes(comp, d_plot, colour = K, group = K)) +
  geom_line(linewidth = 0.6) + geom_point(size = 1.6) +
  scale_y_log10(breaks = 10^c(-16, -12, -8, -4, 0),
                labels = c("1e-16", "1e-12", "1e-8", "1e-4", "1")) +
  scale_colour_manual(values = K_COL, name = "K") +
  labs(x = "Component", y = "Singular value / largest",
       title = "Spectrum of cross-association matrix") +
  theme_rev + theme(legend.title = element_text(), legend.position = "right")
rk <- RK[exp == "gran_fixed" & method == "gpls" & noise == 0.8]
rk_long <- rbind(
  rk[, .(K_meta, what = "Numerical rank", value = numerical_rank_mean)],
  rk[, .(K_meta, what = "Upper bound (K - 1)", value = rank_bound)],
  rk[, .(K_meta, what = "Effective rank (entropy)", value = entropy_rank_mean)],
  rk[, .(K_meta, what = "Participation ratio", value = participation_ratio_mean)])
rk_long[, what := factor(what, levels = unique(what))]
p_e <- ggplot(rk_long, aes(factor(K_meta), value, colour = what, shape = what, group = what)) +
  geom_line(aes(linetype = what), linewidth = 0.6) + geom_point(aes(size = what)) +
  scale_colour_manual(values = c("#257de0", "#191919", "#f47230", "#00b894")) +
  scale_shape_manual(values = c(16, 1, 17, 15)) +
  scale_size_manual(values = c(1.6, 3.4, 2, 2)) +
  scale_linetype_manual(values = c("solid", "blank", "solid", "solid")) +
  labs(x = "Metadata categories (K)", y = "Rank", title = "Rank of cross-association matrix") +
  theme_rev + theme(legend.position = "right")
fig1 <- (p_a + p_b + p_c + plot_layout(guides = "collect") & theme(legend.position = "bottom")) /
  (p_d + p_e) + plot_layout(heights = c(1.15, 1)) + plot_annotation(tag_levels = "a")
save_fig(fig1, "FigR1_granularity", 200, 150)

# ---- supplementary: 全ノイズ水準 × 全 truth level ----------------------------
gs <- g[metric %in% c("knn_acc_mean", "ARI_mean")]
gs[, noise_f := paste0("noise SD = ", noise)]
gs[, tl := factor(paste0("truth: ", sub("L", "", truth_level), " classes"),
                  levels = paste0("truth: ", c(20, 10, 5, 3), " classes"))]
for (met in c("knn_acc_mean", "ARI_mean")) {
  p <- line_ci(gs[metric == met], "K", ms1, "Metadata categories (K)", METRIC_LAB[[met]], 0.25) +
    facet_grid(noise_f ~ tl) + coord_cartesian(ylim = c(0, 1))
  save_fig(p, paste0("FigS_granularity_fixed_", sub("_mean", "", met)), 200, 150)
}
# ---- supplementary: A2 (真のクラス数 = K) ------------------------------------
g2 <- S[exp == "gran_matched" & k_rule == "Km1" & method %in% ms1 &
          metric %in% c("knn_acc_mean", "ARI_mean", "NMI_mean")]
g2[, K := factor(K_meta)]; g2[, noise_f := paste0("noise SD = ", noise)]
g2[, metric_f := factor(METRIC_LAB[metric], levels = METRIC_LAB)]
p <- line_ci(g2, "K", ms1, "Classes = metadata categories (K)", "Score", 0.25) +
  facet_grid(noise_f ~ metric_f) + coord_cartesian(ylim = c(0, 1))
save_fig(p, "FigS_granularity_matched", 190, 150)

# =============================================================================
# FigR2: class imbalance × normalisation
# =============================================================================
ms2 <- cca_ms(c("gpls", "gpls_sqrt", "gpls_mean", "aggpca", "aggpca_ls", "gcca_pos"))
SC_LAB <- c(balanced = "Balanced", moderate_same = "Moderate\n(same)",
            moderate_diff = "Moderate\n(reversed)", high_same = "High\n(same)",
            high_diff = "High\n(reversed)")
b <- S[exp == "imbalance" & k_rule == "Km1" & method %in% ms2 &
         metric %in% c("knn_acc_mean", "macroF1_mean", "ARI_mean")]
b[, sc := factor(SC_LAB[scenario], levels = SC_LAB)]
b[, metric_f := factor(METRIC_LAB[metric], levels = METRIC_LAB[c("knn_acc_mean", "macroF1_mean", "ARI_mean")])]
dot_ci <- function(d, ms) ggplot(d, aes(sc, mean, colour = method, shape = method, fill = method)) +
  geom_errorbar(aes(ymin = ci_lo, ymax = ci_hi), width = 0, linewidth = 0.5,
                position = position_dodge(width = 0.7)) +
  geom_point(size = 1.9, position = position_dodge(width = 0.7)) +
  sc_method(ms) + labs(x = "Class-size distribution (X1 vs X2)", y = "Score") +
  coord_cartesian(ylim = c(0, 1)) + theme_rev
p_top <- dot_ci(b[noise == 0.8], ms2) + facet_wrap(~metric_f, nrow = 1)

PC <- rd("perclass_summary.tsv")
pc <- PC[k_rule == "Km1" & noise == 0.8 & method %in% ms2 & scenario %in% c("high_same", "high_diff")]
pc[, sc := factor(ifelse(scenario == "high_same", "High imbalance (same)", "High imbalance (reversed)"),
                  levels = c("High imbalance (same)", "High imbalance (reversed)"))]
pc[, dir_f := ifelse(direction == "1to2", "reference X1 -> query X2", "reference X2 -> query X1")]
pc[, cls := factor(paste0("class ", class, "\n", n_source, " -> ", n_target))]
p_bot <- ggplot(pc, aes(cls, mean, colour = method, shape = method, fill = method)) +
  geom_errorbar(aes(ymin = ci_lo, ymax = ci_hi), width = 0, linewidth = 0.5,
                position = position_dodge(width = 0.7)) +
  geom_point(size = 1.7, position = position_dodge(width = 0.7)) + sc_method(ms2) +
  facet_wrap(~sc + dir_f, nrow = 1, scales = "free_x") +
  labs(x = "Class (n in reference -> n in query)", y = "Per-class accuracy (recall)") +
  coord_cartesian(ylim = c(0, 1)) + theme_rev +
  theme(axis.text.x = element_text(size = 5.5), legend.position = "none")
fig2 <- p_top / p_bot + plot_annotation(tag_levels = "a")
save_fig(fig2, "FigR2_imbalance", 230, 160)

bs <- b; bs[, noise_f := paste0("noise SD = ", noise)]
save_fig(dot_ci(bs, ms2) + facet_grid(noise_f ~ metric_f), "FigS_imbalance_all_noise", 230, 170)

# =============================================================================
# FigR3: metadata quality
# =============================================================================
ms3 <- cca_ms(c("gpls", "aggpca", "aggpca_ls", "gcca", "gcca_pos"))
cq <- S[exp == "corruption" & k_rule == "Km1" & metric %in% c("knn_acc_mean", "ARI_mean")]
cq[, noise_f := paste0("noise SD = ", noise)]
cq[, metric_f := factor(METRIC_LAB[metric], levels = METRIC_LAB[c("knn_acc_mean", "ARI_mean")])]
fr <- cq[grepl("^frac", variant) & method %in% ms3]
fr[, frac := as.numeric(sub("frac", "", variant))]
ref <- cq[method == "pls_paired"]
p3 <- line_ci(fr, "frac", ms3, "Fraction of mislabelled samples in the metadata", "Score") +
  geom_hline(data = ref, aes(yintercept = mean, linetype = "Paired PLS (paired samples; reference)"),
             colour = INK2, linewidth = 0.5) +
  scale_linetype_manual(values = "dashed") +
  facet_grid(metric_f ~ noise_f) + coord_cartesian(ylim = c(0, 1)) +
  scale_x_continuous(breaks = seq(0, 0.8, 0.2))
save_fig(p3, "FigR3_metadata_quality", 220, 130)

# ---- CCA の正則化 lambda (with_gcca のみ) ------------------------------------
if (WITH_CCA) {
lam <- cq[grepl("^frac", variant) & grepl("^gcca_pos", method)]
lam[, frac := as.numeric(sub("frac", "", variant))]
lam[, lambda := ifelse(method == "gcca_pos", "1e-6 (default)", sub("gcca_pos_l", "", method))]
lam[, lambda := factor(lambda, levels = c("1e-6 (default)", "0.01", "1", "100"))]
gp <- cq[grepl("^frac", variant) & method == "gpls"]
gp[, frac := as.numeric(sub("frac", "", variant))]
pl <- ggplot(lam, aes(frac, mean, colour = lambda, group = lambda)) +
  geom_line(data = gp, aes(frac, mean, linetype = "guided-PLS"), colour = INK, linewidth = 0.6,
            inherit.aes = FALSE) +
  geom_line(linewidth = 0.6) + geom_errorbar(aes(ymin = ci_lo, ymax = ci_hi), width = 0, linewidth = 0.4) +
  geom_point(size = 1.6) +
  scale_colour_manual(values = c("#a9dcae", "#5fbf6b", "#008a17", "#00480c"),
                      name = "guided-CCA (positive eigenvalues), lambda") +
  scale_linetype_manual(values = "dashed", name = NULL) +
  facet_grid(metric_f ~ noise_f) + coord_cartesian(ylim = c(0, 1)) +
  labs(x = "Fraction of mislabelled samples in the metadata", y = "Score") +
  theme_rev + theme(legend.title = element_text(size = 8))
save_fig(pl, "FigS_cca_lambda", 220, 130)
}

# =============================================================================
# FigR4: computational cost
# =============================================================================
C <- rd("cost_summary.tsv")
# guidedPLS v1.3.1: 既定 (solver = "auto") は thin QR。full SVD は solver = "svd"。
C_LAB <- c(gpls_qr = "guided-PLS (thin QR, default)", gpls_svd = "guided-PLS (full SVD)",
           gpls_irlba = "guided-PLS (truncated SVD)", aggpca = "Aggregated PCA",
           gcca = "guided-CCA (package)", gcca_pos = "guided-CCA (positive eigenvalues)")
C_COL <- c(gpls_qr = "#257de0", gpls_svd = "#666666", gpls_irlba = "#6a4ce2", aggpca = "#f47230",
           gcca = "#ee7fac", gcca_pos = "#008a17")
C_SHP <- c(gpls_qr = 16, gpls_svd = 1, gpls_irlba = 15, aggpca = 18, gcca = 4, gcca_pos = 8)
c_ms <- intersect(cca_ms(names(C_LAB)), unique(C$method))
C <- C[method %in% c_ms]
cp <- function(y, ylab) ggplot(C, aes(p1 + p2, .data[[y]], colour = method, shape = method, group = method)) +
  geom_line(linewidth = 0.6) + geom_point(size = 2.2) +
  scale_x_log10(breaks = sort(unique(C$p1 + C$p2))) + scale_y_log10() +
  scale_colour_manual(values = C_COL[c_ms], labels = C_LAB[c_ms], breaks = c_ms) +
  scale_shape_manual(values = C_SHP[c_ms], labels = C_LAB[c_ms], breaks = c_ms) +
  labs(x = "Total number of features (p1 + p2)", y = ylab) + theme_rev +
  guides(colour = guide_legend(nrow = 2, byrow = TRUE))
fig4 <- cp("time_mean", "Fit time (s, 1 thread)") + cp("rss_peak_mb_mean", "Peak memory (RSS, MB)") +
  plot_layout(guides = "collect") + plot_annotation(tag_levels = "a") & theme(legend.position = "bottom")
save_fig(fig4, "FigR4_cost", 190, 95)
cat("Done.\n")
