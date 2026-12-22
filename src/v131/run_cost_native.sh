#!/usr/bin/env bash
# =============================================================================
# 実験 E の計測を、コンテナを使わずに conda 環境の R と専用ライブラリ
# (output/v131/Rlib) で行う。2026-12-08 の v1.2.1 の記録と同じ R / BLAS での参考値。
# 正式な計測はワークフロー (v131_cost_bench) の値。1 プロセスずつ直列に実行する。
# =============================================================================
# Usage: bash src/v131/run_cost_native.sh <out_dir>     (R は conda 環境 r-guidedpls のもの)
set -euo pipefail
out=${1:-output/v131/cost_native}
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
mkdir -p "$out/runs" "$out/scores"
for rep in 1 2 3; do for p1 in 500 1000 2000 4000; do for m in gpls_svd gpls_qr gpls_irlba aggpca; do
  Rscript src/v131/bench_cost_v131.R output/v131/Rlib 1.3.1 e6c1678c3fe36edc4ac68cdbacaa0234e584c161 \
      $m $p1 100 5 0.8 $rep "$out/runs/${m}_p${p1}_rep${rep}.tsv" "$out/scores/${m}_p${p1}_rep${rep}.rds" | tail -n 1
done; done; done
first=$(ls "$out"/runs/*.tsv | head -n 1)
head -n 1 "$first" > "$out/cost.tsv"
for f in "$out"/runs/*.tsv; do tail -n +2 "$f" >> "$out/cost.tsv"; done
Rscript src/v131/check_cost_scores.R "$out/scores" "$out/cost_score_check.tsv" > /dev/null
