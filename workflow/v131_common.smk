# =============================================================================
# guidedPLS v1.3.1 (2026-12-22 移行) — 両ワークフロー共通の定義
#   - 専用ライブラリ output/v131/Rlib (固定 SHA)。conda 環境 (v1.2.0) と
#     output/revision/Rlib (v1.2.1) は変更しない。
#   - fit のルールには container: を付けてある。--use-singularity
#     (--software-deployment-method apptainer) を付けると、専用ライブラリの代わりに
#     同じ SHA の GHCR イメージの guidedPLS を使う。
# =============================================================================
import yaml

with open("config/config_v131.yaml") as _f:
    V131 = yaml.safe_load(_f)

V131_ROOT  = V131["out_root"]
V131_LIB   = V131["rlib"]
V131_ARGS  = f'{V131["rlib"]} {V131["guidedpls_version"]} {V131["guidedpls_sha"]}'
# setuid なしの singularity (conda 版など) は .sif を実行のたびに展開するので遅い。
# その場合は sandbox を一度作り、--config v131_container=<sandbox のパス> で渡す。
V131_IMAGE = config.get("v131_container",
                        "docker://ghcr.io/rikenbit/guidedpls:" + V131["guidedpls_sha"][:7])
V131_ONE_THREAD = "export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1;"

rule v131_setup_rlib:
    output:
        versions = V131_LIB + "/versions.tsv",
    params:
        lib = V131_LIB,
        ver = V131["guidedpls_version"],
        sha = V131["guidedpls_sha"],
    shell:
        """
        Rscript src/v131/setup_rlib_v131.R {params.lib} {params.ver} {params.sha} {output.versions}
        """
