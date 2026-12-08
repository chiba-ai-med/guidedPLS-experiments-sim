# =============================================================================
# Revision: private R library と極小テスト
# =============================================================================

rule rev_setup_rlib:
    output:
        versions = config["rlib"] + "/versions.tsv",
    params:
        lib      = config["rlib"],
        sha_gpls = config["guidedpls_sha"],
        sha_it   = config["itensor_sha"],
    shell:
        """
        Rscript src/revision/setup_rlib.R \
            {params.lib} {params.sha_gpls} {params.sha_it} {output.versions}
        """

# 極小データでの動作確認。これが通らない限り本実験の fit は走らない。
rule rev_tiny_test:
    input:
        versions = config["rlib"] + "/versions.tsv",
        src = ["src/revision/common.R", "src/revision/methods.R"],
    output:
        log = REV + "/test/tiny_test.log",
    params:
        lib = config["rlib"],
    shell:
        ONE_THREAD + " Rscript src/revision/test_tiny.R {params.lib} {output.log}"
