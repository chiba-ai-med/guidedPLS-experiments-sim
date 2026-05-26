# =============================================================================
# Analysis rules
#   - run_guidedpls : guided-PLS on diagonal data, per metadata quality
#   - run_pls_paired: classical 2-block PLS on paired data (positive control)
# =============================================================================

rule run_guidedpls:
    input:
        x1  = "output/sim/noise{noise}_seed{seed}/X1.csv",
        x2  = "output/sim/noise{noise}_seed{seed}/X2.csv",
        y1  = "output/sim/noise{noise}_seed{seed}/Y_{quality}_1.csv",
        y2  = "output/sim/noise{noise}_seed{seed}/Y_{quality}_2.csv",
    output:
        s1    = "output/analysis/noise{noise}_seed{seed}/guidedpls_{quality}/scoreX1.csv",
        s2    = "output/analysis/noise{noise}_seed{seed}/guidedpls_{quality}/scoreX2.csv",
        rdata = "output/analysis/noise{noise}_seed{seed}/guidedpls_{quality}/model.RData",
    params:
        sim_dir = "output/sim/noise{noise}_seed{seed}",
        out_dir = "output/analysis/noise{noise}_seed{seed}/guidedpls_{quality}",
        r_dim   = config["guidedpls_r"],
    wildcard_constraints:
        quality = "|".join(config["metadata_qualities"]),
    shell:
        """
        Rscript src/run_guidedpls.R \
            {params.sim_dir} {wildcards.quality} {params.r_dim} {params.out_dir}
        """

rule run_pls_paired:
    input:
        x1 = "output/sim/noise{noise}_seed{seed}/X1_paired.csv",
        x2 = "output/sim/noise{noise}_seed{seed}/X2_paired.csv",
    output:
        s1    = "output/analysis/noise{noise}_seed{seed}/pls_paired/scoreX1.csv",
        s2    = "output/analysis/noise{noise}_seed{seed}/pls_paired/scoreX2.csv",
        rdata = "output/analysis/noise{noise}_seed{seed}/pls_paired/model.RData",
    params:
        sim_dir = "output/sim/noise{noise}_seed{seed}",
        out_dir = "output/analysis/noise{noise}_seed{seed}/pls_paired",
        r_dim   = config["guidedpls_r"],
    shell:
        """
        Rscript src/run_pls_paired.R {params.sim_dir} {params.r_dim} {params.out_dir}
        """
