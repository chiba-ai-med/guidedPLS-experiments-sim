# =============================================================================
# Analysis rules
#   - run_guidedpls : guided-PLS on diagonal data, per metadata quality
#                     (guidedPLS v1.3.1, solver = "qr"; 出力は output/v131/fig2/analysis/)
#   - run_pls_paired: classical 2-block PLS on paired data (positive control)
# =============================================================================

rule run_guidedpls:
    input:
        x1  = "output/sim/noise{noise}_seed{seed}/X1.csv",
        x2  = "output/sim/noise{noise}_seed{seed}/X2.csv",
        y1  = "output/sim/noise{noise}_seed{seed}/Y_{quality}_1.csv",
        y2  = "output/sim/noise{noise}_seed{seed}/Y_{quality}_2.csv",
        lib = V131_LIB + "/versions.tsv",
    output:
        s1    = FIG2_V131 + "/analysis/noise{noise}_seed{seed}/guidedpls_{quality}/scoreX1.csv",
        s2    = FIG2_V131 + "/analysis/noise{noise}_seed{seed}/guidedpls_{quality}/scoreX2.csv",
        rdata = FIG2_V131 + "/analysis/noise{noise}_seed{seed}/guidedpls_{quality}/model.RData",
    log:
        FIG2_V131 + "/analysis/noise{noise}_seed{seed}/guidedpls_{quality}/run.log",
    params:
        sim_dir = "output/sim/noise{noise}_seed{seed}",
        out_dir = FIG2_V131 + "/analysis/noise{noise}_seed{seed}/guidedpls_{quality}",
        r_dim   = config["guidedpls_r"],
        solver  = V131["solver"],
    wildcard_constraints:
        quality = "|".join(config["metadata_qualities"]),
    container:
        V131_IMAGE
    shell:
        V131_ONE_THREAD + """
        Rscript src/run_guidedpls.R \
            {params.sim_dir} {wildcards.quality} {params.r_dim} {params.out_dir} \
            """ + V131_ARGS + """ {params.solver} > {log} 2>&1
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
