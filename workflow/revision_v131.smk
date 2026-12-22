# =============================================================================
# Revision: guidedPLS v1.3.1 での再計算 (2026-12-22)
#
# 再計算するのは、実装が変わった次の fit だけ (k_rule = "Km1", 680 データセット):
#   gpls      : guidedPLS(solver = "qr")        (2026-12-08 版は v1.2.1 の full SVD)
#   aggpca    : aggrPCA(proj = "unit")          (2026-12-08 版は実験側の fit_aggpca())
#   aggpca_ls : aggrPCA(proj = "ls")
# 入力は rev_simulate* が作った sim.rds をそのまま読む。gpls_sqrt, gpls_mean,
# pls_paired, guided-CCA, k_rule = "K", 特異値とランクの解析、成分ごとの診断は
# 2026-12-08 版の結果 (output/revision/) を再利用する。
#
# 出力はすべて output/v131/ 以下。output/revision/ には書き込まない。
# =============================================================================

VREV         = V131_ROOT + "/revision"
V131_METHODS = V131["revision_methods"]
V131_TABLES  = ["metrics", "perclass", "fit_stats", "spectrum"]     # 再計算分だけの表
MIGRATION    = "plot/Figures/v131_migration"                       # 追跡用の小さな表

# 極小データと代表データセットでの照合。これが通らない限り全件の fit は走らない。
rule v131_test:
    input:
        lib = V131_LIB + "/versions.tsv",
        src = ["src/v131/test_v131.R", "src/v131/use_v131.R", "src/v131/compare_helpers.R"],
    output:
        log = V131_ROOT + "/test/test_v131.log",
        tsv = V131_ROOT + "/test/test_v131.tsv",
    shell:
        V131_ONE_THREAD + """
        Rscript src/v131/test_v131.R config/config_v131.yaml config/config_revision.yaml \
            {output.log} {output.tsv}
        """

rule v131_run_methods:
    input:
        sim  = REV + "/{exp}/sim/{scenario}_noise{noise}_seed{seed}/sim.rds",
        test = V131_ROOT + "/test/test_v131.log",
    output:
        scores   = VREV + "/{exp}/fit/{scenario}_noise{noise}_seed{seed}/scores.rds",
        fit      = VREV + "/{exp}/fit/{scenario}_noise{noise}_seed{seed}/fit_stats.tsv",
        spectrum = VREV + "/{exp}/fit/{scenario}_noise{noise}_seed{seed}/spectrum.tsv",
    log:
        VREV + "/{exp}/fit/{scenario}_noise{noise}_seed{seed}/run.log",
    params:
        k_max   = lambda wc: config["experiments"][wc.exp]["k_max"],
        methods = ",".join(V131_METHODS),
        solver  = V131["solver"],
    container:
        V131_IMAGE
    shell:
        V131_ONE_THREAD + """
        Rscript src/revision/run_methods_v131.R {input.sim} {params.k_max} {params.methods} \
            """ + V131_ARGS + """ {params.solver} \
            {output.scores} {output.fit} {output.spectrum} > {log} 2>&1
        """

# 評価スクリプトは rev_evaluate と同じ。k_rule = "Km1" だけを評価する。
rule v131_evaluate:
    input:
        sim    = REV + "/{exp}/sim/{scenario}_noise{noise}_seed{seed}/sim.rds",
        scores = VREV + "/{exp}/fit/{scenario}_noise{noise}_seed{seed}/scores.rds",
    output:
        metrics  = VREV + "/{exp}/eval/{scenario}_noise{noise}_seed{seed}/metrics.tsv",
        perclass = VREV + "/{exp}/eval/{scenario}_noise{noise}_seed{seed}/perclass.tsv",
    params:
        knn_k = config["eval_knn_k"],
    shell:
        ONE_THREAD + """
        Rscript src/revision/evaluate_revision.R \
            {input.sim} {input.scores} {params.knn_k} \
            {output.metrics} {output.perclass} - Km1 > /dev/null
        """

# 2026-12-08 版との一対一の照合 (スコア, 特異値, 評価値, 予測ラベル, クラスタ割当)
rule v131_compare_dataset:
    input:
        sim      = REV + "/{exp}/sim/{scenario}_noise{noise}_seed{seed}/sim.rds",
        old_sc   = REV + "/{exp}/fit/{scenario}_noise{noise}_seed{seed}/scores.rds",
        old_sp   = REV + "/{exp}/fit/{scenario}_noise{noise}_seed{seed}/spectrum.tsv",
        old_m    = REV + "/{exp}/eval/{scenario}_noise{noise}_seed{seed}/metrics.tsv",
        old_pc   = REV + "/{exp}/eval/{scenario}_noise{noise}_seed{seed}/perclass.tsv",
        new_sc   = VREV + "/{exp}/fit/{scenario}_noise{noise}_seed{seed}/scores.rds",
        new_m    = VREV + "/{exp}/eval/{scenario}_noise{noise}_seed{seed}/metrics.tsv",
    output:
        scores  = VREV + "/{exp}/compare/{scenario}_noise{noise}_seed{seed}/scores.tsv",
        metrics = VREV + "/{exp}/compare/{scenario}_noise{noise}_seed{seed}/metrics.tsv",
        assign  = VREV + "/{exp}/compare/{scenario}_noise{noise}_seed{seed}/assign.tsv",
    params:
        ds      = "{scenario}_noise{noise}_seed{seed}",
        knn_k   = config["eval_knn_k"],
        methods = ",".join(V131_METHODS),
    shell:
        ONE_THREAD + """
        Rscript src/v131/compare_dataset.R {input.sim} \
            """ + REV + """/{wildcards.exp}/fit/{params.ds} """ + REV + """/{wildcards.exp}/eval/{params.ds} \
            """ + VREV + """/{wildcards.exp}/fit/{params.ds} """ + VREV + """/{wildcards.exp}/eval/{params.ds} \
            {params.knn_k} {params.methods} {output.scores} {output.metrics} {output.assign} > /dev/null
        """

_V131_STAGE = {"metrics": "eval", "perclass": "eval", "fit_stats": "fit", "spectrum": "fit"}

rule v131_aggregate:
    input:
        lambda wc: [f"{VREV}/{exp}/{_V131_STAGE[wc.vtable]}/{ds}/{wc.vtable}.tsv"
                    for exp in EXPS for ds in datasets(exp)],
    output:
        tsv = VREV + "/tables_new/{vtable}.tsv",
    wildcard_constraints:
        vtable = "|".join(V131_TABLES),
    run:
        header = None
        with open(output.tsv, "w") as out:
            for fp in input:
                with open(fp) as f:
                    h = f.readline()
                    if header is None:
                        header = h
                        out.write(h)
                    elif h != header:
                        raise ValueError(f"header mismatch: {fp}")
                    for line in f:
                        out.write(line)

# 2026-12-08 版の表に再計算分を差し込む (集計 rev_summarize の入力)
rule v131_merge_tables:
    input:
        old = expand(REV + "/tables/{table}.tsv", table=TABLES),
        new = expand(VREV + "/tables_new/{vtable}.tsv", vtable=V131_TABLES),
    output:
        expand(VREV + "/tables/{table}.tsv", table=TABLES),
        prov = VREV + "/tables/provenance.tsv",
    params:
        methods = ",".join(V131_METHODS),
    shell:
        """
        Rscript src/v131/merge_tables.R """ + REV + """/tables """ + VREV + """/tables_new \
            {params.methods} """ + VREV + """/tables
        """

# -----------------------------------------------------------------------------
# 実験 E: 計算コスト (v1.3.1)。1 手法・1 サイズ・1 seed を 1 プロセスで測る。
#   threads に全コアを割り当て、計測ジョブどうしや他のジョブと並走させない。
# -----------------------------------------------------------------------------
rule v131_cost_bench:
    input:
        test = V131_ROOT + "/test/test_v131.log",
    output:
        tsv    = V131_ROOT + "/cost/runs/{cmethod}_p{p1}_rep{rep}.tsv",
        scores = V131_ROOT + "/cost/scores/{cmethod}_p{p1}_rep{rep}.rds",
    wildcard_constraints:
        cmethod = "|".join(V131["cost_methods"]), p1 = "[0-9]+", rep = "[0-9]+",
    threads: workflow.cores
    params:
        n_pc  = config["cost"]["n_per_class"],
        K     = config["cost"]["n_classes"],
        noise = config["cost"]["noise"],
    container:
        V131_IMAGE
    shell:
        V131_ONE_THREAD + """
        Rscript src/v131/bench_cost_v131.R """ + V131_ARGS + """ {wildcards.cmethod} {wildcards.p1} \
            {params.n_pc} {params.K} {params.noise} {wildcards.rep} {output.tsv} {output.scores}
        """

rule v131_cost_aggregate:
    input:
        expand(V131_ROOT + "/cost/runs/{cmethod}_p{p1}_rep{rep}.tsv",
               cmethod=V131["cost_methods"], p1=config["cost"]["p1"], rep=config["cost"]["reps"]),
    output:
        tsv   = VREV + "/tables/cost.tsv",
        check = VREV + "/tables/cost_score_check.tsv",
    shell:
        """
        head -n 1 {input[0]} > {output.tsv}
        for f in {input}; do tail -n +2 $f >> {output.tsv}; done
        Rscript src/v131/check_cost_scores.R """ + V131_ROOT + """/cost/scores {output.check}
        """

# -----------------------------------------------------------------------------
# 照合結果のまとめ (version 管理対象の小さな表)。Figure 2 側の照合
# (workflow/Snakefile の compare_fig2_v131) が先に済んでいること。
# -----------------------------------------------------------------------------
rule v131_migration_summary:
    input:
        cmp   = lambda wc: [f"{VREV}/{exp}/compare/{ds}/scores.tsv" for exp in EXPS for ds in datasets(exp)],
        fs    = VREV + "/tables_new/fit_stats.tsv",
        prov  = VREV + "/tables/provenance.tsv",
        cost  = VREV + "/tables/cost.tsv",
        check = VREV + "/tables/cost_score_check.tsv",
        test  = V131_ROOT + "/test/test_v131.tsv",
        fig2  = V131_ROOT + "/fig2/compare/scores.tsv",
        man   = "plot/Figures/archive_pre_v131/revision/tables/manifest_datasets.tsv",   # 2026-12-09 版の manifest
    output:
        counts = MIGRATION + "/revision_counts.tsv",
        cost   = MIGRATION + "/cost_runs.tsv",
    params:
        methods = ",".join(V131_METHODS),
    shell:
        """
        Rscript src/v131/summarize_comparison.R """ + VREV + """ \
            {input.man} config/config_revision.yaml \
            {params.methods} """ + V131_ROOT + """/fig2/compare """ + MIGRATION + """
        cp {input.prov} """ + MIGRATION + """/revision_provenance.tsv
        cp {input.cost} {output.cost}
        cp {input.check} """ + MIGRATION + """/cost_score_check.tsv
        cp {input.test} """ + MIGRATION + """/small_scale_checks.tsv
        cp """ + V131_ROOT + """/test/test_v131.log """ + MIGRATION + """/small_scale_checks.log
        Rscript src/v131/collect_environment.R """ + V131_ROOT + """ """ + MIGRATION + """/environment_runs.tsv
        cp """ + V131_LIB + """/versions.tsv """ + MIGRATION + """/environment_library.tsv
        """
