# =============================================================================
# Revision: 手法の実行
#   1 データセットにつき 1 ジョブ。全 metadata variant × 全手法を同一プロセスで
#   実行する (手法間で入力データが完全に一致)。
# =============================================================================

rule rev_run_methods:
    input:
        sim  = REV + "/{exp}/sim/{scenario}_noise{noise}_seed{seed}/sim.rds",
        test = REV + "/test/tiny_test.log",
    output:
        scores   = REV + "/{exp}/fit/{scenario}_noise{noise}_seed{seed}/scores.rds",
        fit      = REV + "/{exp}/fit/{scenario}_noise{noise}_seed{seed}/fit_stats.tsv",
        spectrum = REV + "/{exp}/fit/{scenario}_noise{noise}_seed{seed}/spectrum.tsv",
    log:
        REV + "/{exp}/fit/{scenario}_noise{noise}_seed{seed}/run.log",
    shell:
        ONE_THREAD + """
        Rscript src/revision/run_methods.R \
            {input.sim} config/config_revision.yaml {wildcards.exp} \
            {output.scores} {output.fit} {output.spectrum} > {log} 2>&1
        """
