# =============================================================================
# Figure 2 generation rule
# =============================================================================

rule figure_2:
    input:
        metrics = FIG2_V131 + "/evaluation/metrics.csv",
        # Fig 2A 用の代表 sim: 最高 noise を使って「rescue」を可視化
        # (pls_paired は output/analysis/, guided-PLS は v1.3.1 の結果)
        rep_scores = [
            ("output/analysis" if c == "pls_paired" else FIG2_V131 + "/analysis")
            + f"/noise{max(config['noise_levels'])}_seed{config['seeds'][0]}/{c}/scoreX1.csv"
            for c in CONDITIONS
        ],
    output:
        bars     = "plot/Figures/main/Fig2B_metric_bars.png",
        leg_a    = "plot/Figures/main/Fig2A_legend.png",
        leg_bc   = "plot/Figures/main/Fig2_legend_methods.png",
        tbl      = "plot/Figures/supplementary/Fig2_summary_table.csv",
    params:
        sim_root  = "output/sim",
        out_dir   = "plot/Figures/main",
        suppl_dir = "plot/Figures/supplementary",
        guided_root = FIG2_V131 + "/analysis",
    shell:
        """
        mkdir -p {params.out_dir} {params.suppl_dir}
        Rscript src/plot_figure2.R \
            {input.metrics} {params.sim_root} {params.out_dir} {params.suppl_dir} \
            {params.guided_root}
        """

# =============================================================================
# 潜在次元数 k = 5 (改訂前) と k = 4 (改訂後) の比較表
#   改訂前の結果は plot/Figures/archive_fig2_k5/ に保存してある (version 管理対象)。
#   k = 4 の列は 2026-12-09 版 (guidedPLS v1.2.0) の output/evaluation/metrics.csv。
#   v1.2.0 どうしの比較なので、v1.3.1 への移行では作り直さない。
# =============================================================================
rule figure_2_k_comparison:
    input:
        k5_unseeded = "plot/Figures/archive_fig2_k5/metrics_k5_unseeded.csv",
        k5_seeded   = "plot/Figures/archive_fig2_k5/metrics_k5_seeded.csv",
        k4          = "output/evaluation/metrics.csv",
    output:
        csv = "plot/Figures/supplementary/Fig2_k5_vs_k4_comparison.csv",
    shell:
        """
        Rscript src/compare_fig2_k.R \
            {input.k5_unseeded} {input.k5_seeded} {input.k4} {output.csv}
        """

# =============================================================================
# 2026-12-09 版 (guidedPLS v1.2.0, full SVD) と v1.3.1 (solver = "qr") の照合
# =============================================================================
rule compare_fig2_v131:
    input:
        new = expand(FIG2_V131 + "/evaluation/noise{noise}_seed{seed}/{condition}.csv",
                     noise=config["noise_levels"], seed=config["seeds"], condition=GUIDED_CONDITIONS),
        old = expand("output/evaluation/noise{noise}_seed{seed}/{condition}.csv",
                     noise=config["noise_levels"], seed=config["seeds"], condition=GUIDED_CONDITIONS),
    output:
        scores  = FIG2_V131 + "/compare/scores.tsv",
        metrics = FIG2_V131 + "/compare/metrics.tsv",
        assign  = FIG2_V131 + "/compare/assign.tsv",
    params:
        knn_k = config["eval_knn_k"],
    shell:
        """
        Rscript src/v131/compare_fig2.R output/sim output/analysis output/evaluation \
            """ + FIG2_V131 + """/analysis """ + FIG2_V131 + """/evaluation {params.knn_k} \
            {output.scores} {output.metrics} {output.assign}
        """
