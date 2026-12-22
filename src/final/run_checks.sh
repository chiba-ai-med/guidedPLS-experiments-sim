#!/usr/bin/env bash
# =============================================================================
# 最終確認 (Figure 2 と計算コスト図) をまとめて実行する。fit はしない。
#   1. テスト (答えの分かっている小さなデータ)
#   2. Figure 2 の検算
#   3. データセットと fit の数え方
#   4. 計算コスト図の検算
# 必要なもの: R (base のみ)、pdftotext / pdffonts (poppler)。guidedPLS は読み込まない。
# output/ の中間ファイルが無い確認は SKIPPED と記録される。
#
# Usage: bash src/final/run_checks.sh [out_dir]      (リポジトリの最上位で実行)
# =============================================================================
set -euo pipefail
OUT=${1:-plot/Figures/final_revision_v131}
MIG=plot/Figures/v131_migration
TAB=plot/Figures/revision/tables
mkdir -p "$OUT"

Rscript src/final/test_checks.R "$OUT/tests.tsv"
Rscript src/final/check_fig2.R plot/Figures/supplementary/Fig2_summary_table.csv \
    output/v131/fig2/evaluation/metrics.csv output/sim output/analysis output/v131/fig2/analysis \
    "$MIG" plot/Figures/main "$OUT"
Rscript src/final/check_datasets.R plot/Figures/supplementary/Fig2_summary_table.csv \
    output/sim output/revision "$TAB" "$MIG" "$OUT"
Rscript src/final/check_cost.R "$MIG/cost_runs.tsv" "$TAB/cost_summary.tsv" \
    "$MIG/cost_runs_native_reference.tsv" "$TAB/cost_summary_v1.2.1_reference.tsv" \
    "$MIG/cost_score_check.tsv" plot/Figures/revision "$OUT"
Rscript -e 'cat(sprintf("checked with %s, BLAS %s\n", R.version.string, basename(sessionInfo()$BLAS)))' | tee "$OUT/environment.txt"
echo "All checks finished. Tables: $OUT"
