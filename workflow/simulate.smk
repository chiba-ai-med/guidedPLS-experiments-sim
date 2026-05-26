# =============================================================================
# Data simulation rule — diagonal omics + paired (positive control) variants
# =============================================================================

rule simulate_data:
    output:
        # diagonal variant
        x1     = "output/sim/noise{noise}_seed{seed}/X1.csv",
        x2     = "output/sim/noise{noise}_seed{seed}/X2.csv",
        h1     = "output/sim/noise{noise}_seed{seed}/H_truth_1.csv",
        h2     = "output/sim/noise{noise}_seed{seed}/H_truth_2.csv",
        lab1   = "output/sim/noise{noise}_seed{seed}/labels_1.csv",
        lab2   = "output/sim/noise{noise}_seed{seed}/labels_2.csv",
        y_c1   = "output/sim/noise{noise}_seed{seed}/Y_correct_1.csv",
        y_c2   = "output/sim/noise{noise}_seed{seed}/Y_correct_2.csv",
        y_p1   = "output/sim/noise{noise}_seed{seed}/Y_partial_1.csv",
        y_p2   = "output/sim/noise{noise}_seed{seed}/Y_partial_2.csv",
        y_r1   = "output/sim/noise{noise}_seed{seed}/Y_random_1.csv",
        y_r2   = "output/sim/noise{noise}_seed{seed}/Y_random_2.csv",
        # paired variant (positive control)
        x1p    = "output/sim/noise{noise}_seed{seed}/X1_paired.csv",
        x2p    = "output/sim/noise{noise}_seed{seed}/X2_paired.csv",
        hp     = "output/sim/noise{noise}_seed{seed}/H_truth_paired.csv",
        labp   = "output/sim/noise{noise}_seed{seed}/labels_paired.csv",
    params:
        out_dir       = "output/sim/noise{noise}_seed{seed}",
        n_per_class   = config["n_samples_per_class"],
        n_classes     = config["n_classes"],
        p1            = config["n_features_x1"],
        p2            = config["n_features_x2"],
        r_latent      = config["latent_dim"],
        partial_frac  = config["partial_noise_fraction"],
    shell:
        """
        Rscript src/simulate_data.R \
            {params.out_dir} \
            {params.n_per_class} {params.n_classes} \
            {params.p1} {params.p2} {params.r_latent} \
            {wildcards.noise} {params.partial_frac} {wildcards.seed}
        """
