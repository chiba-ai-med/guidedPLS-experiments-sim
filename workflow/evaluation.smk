# =============================================================================
# Evaluation rules — per-condition metrics + aggregated metrics.csv
#
# Condition → label/H_truth file mapping:
#   pls_paired      : labels_paired.csv (両 modality 共有)、H_truth_paired.csv
#   guidedpls_*     : labels_1/2.csv (diagonal、別々)、H_truth_1/2.csv
# =============================================================================

def _label_files(wc):
    sim = f"output/sim/noise{wc.noise}_seed{wc.seed}"
    if wc.condition == "pls_paired":
        return {
            "lab1": f"{sim}/labels_paired.csv",
            "lab2": f"{sim}/labels_paired.csv",
            "h1":   f"{sim}/H_truth_paired.csv",
            "h2":   f"{sim}/H_truth_paired.csv",
        }
    return {
        "lab1": f"{sim}/labels_1.csv",
        "lab2": f"{sim}/labels_2.csv",
        "h1":   f"{sim}/H_truth_1.csv",
        "h2":   f"{sim}/H_truth_2.csv",
    }

rule evaluate_condition:
    input:
        unpack(_label_files),
        s1 = "output/analysis/noise{noise}_seed{seed}/{condition}/scoreX1.csv",
        s2 = "output/analysis/noise{noise}_seed{seed}/{condition}/scoreX2.csv",
    output:
        csv = "output/evaluation/noise{noise}_seed{seed}/{condition}.csv",
    params:
        knn_k = config["eval_knn_k"],
    wildcard_constraints:
        condition = "pls_paired",      # guided-PLS の条件は下の evaluate_condition_v131
    shell:
        """
        Rscript src/evaluate.R \
            {input.s1} {input.s2} \
            {input.lab1} {input.lab2} \
            {input.h1} {input.h2} \
            {wildcards.condition} {params.knn_k} {output.csv} {wildcards.seed}
        """

# guided-PLS (v1.3.1) の評価。評価スクリプトと引数は上と同じ。
rule evaluate_condition_v131:
    input:
        unpack(_label_files),
        s1 = FIG2_V131 + "/analysis/noise{noise}_seed{seed}/{condition}/scoreX1.csv",
        s2 = FIG2_V131 + "/analysis/noise{noise}_seed{seed}/{condition}/scoreX2.csv",
    output:
        csv = FIG2_V131 + "/evaluation/noise{noise}_seed{seed}/{condition}.csv",
    params:
        knn_k = config["eval_knn_k"],
    wildcard_constraints:
        condition = "|".join(GUIDED_CONDITIONS),
    shell:
        """
        Rscript src/evaluate.R \
            {input.s1} {input.s2} \
            {input.lab1} {input.lab2} \
            {input.h1} {input.h2} \
            {wildcards.condition} {params.knn_k} {output.csv} {wildcards.seed}
        """

# 条件ごとの評価結果の場所: pls_paired は 2026-12-09 版、guided-PLS は v1.3.1
def _eval_csv(cond):
    root = "output/evaluation" if cond == "pls_paired" else FIG2_V131 + "/evaluation"
    return root + "/noise{noise}_seed{seed}/" + cond + ".csv"

rule aggregate_metrics:
    input:
        # 行の順序は 2026-12-09 版と同じ (noise → seed → condition)
        [_eval_csv(c).format(noise=n, seed=sd)
         for n in config["noise_levels"] for sd in config["seeds"] for c in CONDITIONS],
    output:
        csv = FIG2_V131 + "/evaluation/metrics.csv",
    run:
        import csv, re, os
        rows = []
        for fp in input:
            m = re.search(r"noise([0-9.]+)_seed([0-9]+)/([^/]+)\.csv$", fp)
            noise, seed, cond = m.group(1), m.group(2), m.group(3)
            with open(fp) as f:
                rdr = csv.DictReader(f)
                for r in rdr:
                    rows.append({
                        "noise_level": float(noise),
                        "seed": int(seed),
                        "condition": r["condition"],
                        "metric": r["metric"],
                        "value": r["value"],
                    })
        os.makedirs(os.path.dirname(output.csv), exist_ok=True)
        with open(output.csv, "w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=[
                "noise_level", "seed", "condition", "metric", "value"
            ])
            w.writeheader(); w.writerows(rows)
