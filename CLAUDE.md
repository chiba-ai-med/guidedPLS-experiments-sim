# CLAUDE.md — project context for future sessions

## Purpose

Simulation-based benchmark for **guidedPLS** on diagonal/unpaired omics data, used to generate **Figure 2** of the guided-PLS manuscript. Ground truth is fully known because the data are synthetic.

## Sibling repositories

- `chiba-ai-med/guidedPLS-experiments-bulk` — bulk RNA-seq (parasite-host)
- `chiba-ai-med/guidedPLS-experiments-sc`   — single-cell multi-omics
- `chiba-ai-med/ImageRegistration-experiments3` — cross-modal image registration

The directory layout, Snakefile pattern (top-level `workflow/Snakefile` that `include:`s sub-`.smk` modules), R-script CLI convention (positional args, invoked via `Rscript src/foo.R …`), and figure-output layout (`plot/Figures/{main,supplementary}/`) all mirror `guidedPLS-experiments-sc`.

## Conditions axis

A single flat enum, expanded in `workflow/Snakefile::build_conditions()`:

- `guidedpls_correct`  — guidedPLS with true metadata
- `guidedpls_partial`  — guidedPLS with `partial_noise_fraction` of labels flipped
- `guidedpls_random`   — guidedPLS with metadata shuffled
- `pls`                — unguided baseline (per-modality SVD, ignores Y)

PCA / CCA were considered as additional baselines but **intentionally excluded**: PCA on diagonal omics reduces to the same per-modality SVD as `pls` (no extra information), and CCA cannot be computed on disjoint-row matrices without degenerating into a guidedPLS variant via class-mean aggregation. The 4 existing conditions already isolate the effect of metadata quality cleanly.

## Scale

5 classes × 100 samples per class, 500 / 400 features for X1 / X2, latent dim 5, 4 noise levels × 5 seeds. ~180 jobs total, completes in ~25 s on 8 cores.

## Smoke test

```bash
snakemake -s workflow/Snakefile --cores 8 -p
```

## R environment

Scripts use the `r-guidedpls` conda env on the dev machine (R 4.5.1, with `guidedPLS`, `RANN`, `cluster`, `ggplot2`, `patchwork`, `yaml`). ARI/NMI are implemented inline in `src/evaluate.R` (no `aricode`/`mclust` dependency).

## guidedPLS API

`guidedPLS::guidedPLS(X1, X2, Y1, Y2, k, cortest=FALSE, fullrank=TRUE, sumcor=FALSE, lambda=1e-6, verbose=FALSE)` — outputs include `$scoreX1`, `$scoreX2`.

## Revision experiments (Bioinformatics major revision)

Separate workflow: `snakemake -s workflow/Snakefile_revision --cores 16 -p` (config `config/config_revision.yaml`, code `src/revision/`, outputs `output/revision/` and `plot/Figures/revision/`). It never writes to the Figure 2 outputs. Results: `docs/revision_simulation_summary.md`; maths: `docs/revision_methods_formulation.md`.

Facts worth knowing before touching it:

- `guidedPLS()` row-standardises `Y`, so column-normalising a one-hot `Y` before the call has no effect. Normalisation variants use the replica `fit_gpls_core()` in `src/revision/methods.R`.
- The cross-association matrix has rank ≤ K−1; the K-th component is numerically arbitrary.
- `guidedPLS(sumcor = TRUE)` errors in v1.2.0 (conda env). The revision workflow uses v1.2.1 from a private library (`output/revision/Rlib`, pinned SHA). The CCA mode returns ± eigenvalue pairs, so k components hold only ⌈k/2⌉ distinct directions; `gcca_pos` is the experiment-side variant that keeps positive eigenvalues only.
- With `--config`, put targets before the flag (`snakemake ... <targets> --config seeds="[1]"`).
