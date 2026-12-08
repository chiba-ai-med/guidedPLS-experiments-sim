# =============================================================================
# Revision: データ生成
#   - rev_simulate          : 粒度 / 不均衡実験 (src/revision/simulate_revision.R)
#   - rev_simulate_existing : 既存 src/simulate_data.R を同じ引数で再実行
#   - rev_corrupt_metadata  : 既存データ + 段階的な誤ラベル metadata
# =============================================================================

rule rev_simulate:
    output:
        sim = REV + "/{exp}/sim/{scenario}_noise{noise}_seed{seed}/sim.rds",
    wildcard_constraints:
        exp = "|".join(SIM_EXPS),
    shell:
        ONE_THREAD + """
        Rscript src/revision/simulate_revision.R \
            config/config_revision.yaml {wildcards.exp} {wildcards.scenario} \
            {wildcards.noise} {wildcards.seed} {output.sim}
        """

# 既存スクリプトを変更せずに再実行する (seed が同じなら既存 output/sim と同一)。
# CSV は sim.rds への変換後に削除する (temp)。
_EXISTING_CSV = [
    "X1", "X2", "H_truth_1", "H_truth_2", "labels_1", "labels_2",
    "Y_correct_1", "Y_correct_2", "Y_partial_1", "Y_partial_2",
    "Y_random_1", "Y_random_2",
    "X1_paired", "X2_paired", "H_truth_paired", "labels_paired",
]

rule rev_simulate_existing:
    output:
        temp(expand(REV + "/corruption/sim_csv/noise{{noise}}_seed{{seed}}/{f}.csv",
                    f=_EXISTING_CSV)),
    params:
        out_dir      = REV + "/corruption/sim_csv/noise{noise}_seed{seed}",
        n_per_class  = BASE["n_samples_per_class"],
        n_classes    = BASE["n_classes"],
        p1           = BASE["n_features_x1"],
        p2           = BASE["n_features_x2"],
        r_latent     = BASE["latent_dim"],
        partial_frac = BASE["partial_noise_fraction"],
    shell:
        ONE_THREAD + """
        Rscript src/simulate_data.R \
            {params.out_dir} \
            {params.n_per_class} {params.n_classes} \
            {params.p1} {params.p2} {params.r_latent} \
            {wildcards.noise} {params.partial_frac} {wildcards.seed}
        """

rule rev_corrupt_metadata:
    input:
        expand(REV + "/corruption/sim_csv/noise{{noise}}_seed{{seed}}/{f}.csv",
               f=_EXISTING_CSV),
    output:
        sim = REV + "/corruption/sim/base_noise{noise}_seed{seed}/sim.rds",
    params:
        csv_dir   = REV + "/corruption/sim_csv/noise{noise}_seed{seed}",
        exist_dir = "output/sim/noise{noise}_seed{seed}",
        fractions = ",".join(str(f) for f in config["experiments"]["corruption"]["fractions"]),
    shell:
        ONE_THREAD + """
        Rscript src/revision/corrupt_metadata.R \
            {params.csv_dir} {params.exist_dir} {params.fractions} \
            {wildcards.noise} {wildcards.seed} {output.sim}
        """
