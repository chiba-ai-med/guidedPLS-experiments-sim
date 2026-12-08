# =============================================================================
# Revision: 統計要約と Figure
# =============================================================================

rule rev_summarize:
    input:
        expand(REV + "/tables/{table}.tsv", table=TABLES),
        cost = REV + "/tables/cost.tsv",
    output:
        summary = "plot/Figures/revision/tables/summary.tsv",
        paired  = "plot/Figures/revision/tables/paired_differences.tsv",
    params:
        in_dir  = REV + "/tables",
        out_dir = "plot/Figures/revision/tables",
    shell:
        """
        Rscript src/revision/summarize_revision.R \
            {params.in_dir} config/config_revision.yaml {params.out_dir}
        """

rule rev_figures:
    input:
        summary = "plot/Figures/revision/tables/summary.tsv",
    output:
        fig1 = "plot/Figures/revision/FigR1_granularity.png",
    params:
        tab_dir = "plot/Figures/revision/tables",
        raw_dir = REV + "/tables",
        out_dir = "plot/Figures/revision",
    shell:
        """
        Rscript src/revision/plot_revision.R \
            {params.tab_dir} {params.raw_dir} {params.out_dir}
        """
