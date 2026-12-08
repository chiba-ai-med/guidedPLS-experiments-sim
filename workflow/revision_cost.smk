# =============================================================================
# Revision: 計算コスト (1 手法 1 プロセス; 時間とピーク RSS)
# =============================================================================

rule rev_cost_bench:
    input:
        test = REV + "/test/tiny_test.log",
    output:
        tsv = REV + "/cost/runs/{method}_p{p1}_rep{rep}.tsv",
    benchmark:
        REV + "/cost/benchmarks/{method}_p{p1}_rep{rep}.txt"
    wildcard_constraints:
        method = "[a-z_]+", p1 = "[0-9]+", rep = "[0-9]+",
    params:
        lib   = config["rlib"],
        n_pc  = config["cost"]["n_per_class"],
        K     = config["cost"]["n_classes"],
        noise = config["cost"]["noise"],
    shell:
        ONE_THREAD + """
        Rscript src/revision/bench_cost.R \
            {params.lib} {wildcards.method} {wildcards.p1} \
            {params.n_pc} {params.K} {params.noise} {wildcards.rep} {output.tsv}
        """

rule rev_cost_aggregate:
    input:
        expand(REV + "/cost/runs/{method}_p{p1}_rep{rep}.tsv",
               method=config["cost"]["methods"], p1=config["cost"]["p1"],
               rep=config["cost"]["reps"]),
    output:
        tsv = REV + "/tables/cost.tsv",
    run:
        header = None
        with open(output.tsv, "w") as out:
            for fp in input:
                with open(fp) as f:
                    h = f.readline()
                    if header is None:
                        header = h
                        out.write(h)
                    for line in f:
                        out.write(line)
