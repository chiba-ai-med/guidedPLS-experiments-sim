# =============================================================================
# Revision: 統計要約と Figure
#   掲載用の表と図 (plot/Figures/revision/) には Metadata-guided CCA を含めない。
#   guided-CCA の表と、guided-CCA を含む図は CCA_ARCHIVE に分けて保存する。
# =============================================================================

CCA_ARCHIVE = "plot/Figures/revision/archive_guided_cca"

rule rev_summarize:
    input:
        expand(REV + "/tables/{table}.tsv", table=TABLES),
        cost = REV + "/tables/cost.tsv",
    output:
        summary = "plot/Figures/revision/tables/summary.tsv",
        paired  = "plot/Figures/revision/tables/paired_differences.tsv",
        cca     = CCA_ARCHIVE + "/tables/summary.tsv",
    params:
        in_dir  = REV + "/tables",
        out_dir = "plot/Figures/revision/tables",
        cca_dir = CCA_ARCHIVE + "/tables",
    shell:
        """
        Rscript src/revision/summarize_revision.R \
            {params.in_dir} config/config_revision.yaml {params.out_dir} {params.cca_dir}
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

rule rev_figures_with_gcca:
    input:
        summary = "plot/Figures/revision/tables/summary.tsv",
        cca     = CCA_ARCHIVE + "/tables/summary.tsv",
    output:
        fig = CCA_ARCHIVE + "/FigS_cca_lambda.png",
    params:
        tab_dir = "plot/Figures/revision/tables",
        cca_dir = CCA_ARCHIVE + "/tables",
        raw_dir = REV + "/tables",
        out_dir = CCA_ARCHIVE,
    shell:
        """
        Rscript src/revision/plot_revision.R \
            {params.tab_dir} {params.raw_dir} {params.out_dir} with_gcca {params.cca_dir}
        """
