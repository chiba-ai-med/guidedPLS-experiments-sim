# =============================================================================
# Figure 2 generation rule
# =============================================================================

rule figure_2:
    input:
        metrics = "output/evaluation/metrics.csv",
        # Fig 2A 用の代表 sim: 最高 noise を使って「rescue」を可視化
        rep_scores = expand(
            "output/analysis/noise{noise}_seed{seed}/{condition}/scoreX1.csv",
            noise=[max(config["noise_levels"])],
            seed=[config["seeds"][0]],
            condition=CONDITIONS,
        ),
    output:
        bars     = "plot/Figures/main/Fig2B_metric_bars.png",
        leg_a    = "plot/Figures/main/Fig2A_legend.png",
        leg_bc   = "plot/Figures/main/Fig2_legend_methods.png",
        tbl      = "plot/Figures/supplementary/Fig2_summary_table.csv",
    params:
        sim_root  = "output/sim",
        out_dir   = "plot/Figures/main",
        suppl_dir = "plot/Figures/supplementary",
    shell:
        """
        mkdir -p {params.out_dir} {params.suppl_dir}
        Rscript src/plot_figure2.R \
            {input.metrics} {params.sim_root} {params.out_dir} {params.suppl_dir}
        """

# =============================================================================
# 潜在次元数 k = 5 (改訂前) と k = 4 (改訂後) の比較表
#   改訂前の結果は plot/Figures/archive_fig2_k5/ に保存してある (version 管理対象)。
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
