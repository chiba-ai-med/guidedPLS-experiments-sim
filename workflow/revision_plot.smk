# =============================================================================
# Revision: 統計要約と Figure
#   掲載用の表と図 (plot/Figures/revision/) には Metadata-guided CCA を含めない。
#   guided-CCA の表と、guided-CCA を含む図は CCA_ARCHIVE に分けて保存する。
# =============================================================================

CCA_ARCHIVE = "plot/Figures/revision/archive_guided_cca"

# 入力は v131_merge_tables の表 (2026-12-08 版に v1.3.1 の再計算分を差し込んだもの)。
# guided-CCA の表は archive_guided_cca/ (2026-12-09 版で固定) を上書きしないよう、
# version 管理外の作業用フォルダに出す。
rule rev_summarize:
    input:
        expand(VREV + "/tables/{table}.tsv", table=TABLES),
        cost     = VREV + "/tables/cost.tsv",
        cost_old = REV + "/tables/cost.tsv",
        counts   = MIGRATION + "/revision_counts.tsv",   # 照合が済んでから集計する
    output:
        summary = "plot/Figures/revision/tables/summary.tsv",
        paired  = "plot/Figures/revision/tables/paired_differences.tsv",
    params:
        in_dir  = VREV + "/tables",
        out_dir = "plot/Figures/revision/tables",
        cca_dir = VREV + "/cca_tables_not_published",
    shell:
        """
        Rscript src/revision/summarize_revision.R \
            {params.in_dir} config/config_revision.yaml {params.out_dir} {params.cca_dir} \
            config/config_v131.yaml {input.cost_old} """ + MIGRATION + """/environment_runs.tsv
        """

rule rev_figures:
    input:
        summary = "plot/Figures/revision/tables/summary.tsv",
    output:
        fig1 = "plot/Figures/revision/FigR1_granularity.png",
    params:
        tab_dir = "plot/Figures/revision/tables",
        raw_dir = VREV + "/tables",
        out_dir = "plot/Figures/revision",
    shell:
        """
        Rscript src/revision/plot_revision.R \
            {params.tab_dir} {params.raw_dir} {params.out_dir}
        """

# guided-CCA を含む版の図 (保存用)。2026-12-09 版で固定してあり、rule all からは
# 呼ばない。作り直す場合は commit cb506fa を使うこと (現在の掲載用の表は
# v1.3.1 の値を含むので、ここで実行すると新旧が混ざる)。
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
