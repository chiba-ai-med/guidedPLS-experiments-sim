# =============================================================================
# Revision: 評価と集約
# =============================================================================

rule rev_evaluate:
    input:
        sim    = REV + "/{exp}/sim/{scenario}_noise{noise}_seed{seed}/sim.rds",
        scores = REV + "/{exp}/fit/{scenario}_noise{noise}_seed{seed}/scores.rds",
    output:
        metrics    = REV + "/{exp}/eval/{scenario}_noise{noise}_seed{seed}/metrics.tsv",
        perclass   = REV + "/{exp}/eval/{scenario}_noise{noise}_seed{seed}/perclass.tsv",
        components = REV + "/{exp}/eval/{scenario}_noise{noise}_seed{seed}/components.tsv",
    params:
        knn_k = config["eval_knn_k"],
    shell:
        ONE_THREAD + """
        Rscript src/revision/evaluate_revision.R \
            {input.sim} {input.scores} {params.knn_k} \
            {output.metrics} {output.perclass} {output.components} > /dev/null
        """

# テーブル種別 → 生成元ステージ
_TABLE_STAGE = {"metrics": "eval", "perclass": "eval", "components": "eval",
                "fit_stats": "fit", "spectrum": "fit"}

def _table_inputs(wc):
    stage = _TABLE_STAGE[wc.table]
    return [f"{REV}/{exp}/{stage}/{ds}/{wc.table}.tsv"
            for exp in EXPS for ds in datasets(exp)]

# 全実験・全データセットの TSV を 1 ファイルに連結 (ヘッダは共通)
rule rev_aggregate:
    input:
        _table_inputs,
    output:
        tsv = REV + "/tables/{table}.tsv",
    run:
        import os
        os.makedirs(os.path.dirname(output.tsv), exist_ok=True)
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
