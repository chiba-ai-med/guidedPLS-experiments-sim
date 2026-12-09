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
- `pls_paired`         — positive control: classical two-block PLS on paired data (same samples in both modalities; no metadata)

`partial_noise_fraction` is 0.5. Figure 2 uses `guidedpls_r: 4` (= K − 1; changed from 5 in the December 2026 revision, old files in `plot/Figures/archive_fig2_k5/`). `src/evaluate.R` seeds its k-means with the data-set seed.

Metadata-only baselines are covered by the revision workflow below (metadata-aggregated PCA), not by Figure 2.

## Scale

5 classes × 100 samples per class, 500 / 400 features for X1 / X2, latent dim 5, 4 noise levels × 5 seeds. ~180 jobs total, completes in under a minute on 8 cores.

## Smoke test

```bash
snakemake -s workflow/Snakefile --cores 8 -p
```

## R environment

Scripts use the `r-guidedpls` conda env on the dev machine (R 4.5.1, with `guidedPLS` v1.2.0 — do not upgrade it; the revision workflow brings its own v1.2.1 —, `RANN`, `cluster`, `ggplot2`, `patchwork`, `yaml`). ARI/NMI are implemented inline in `src/evaluate.R` (no `aricode`/`mclust` dependency).

## guidedPLS API

`guidedPLS::guidedPLS(X1, X2, Y1, Y2, k, cortest=FALSE, fullrank=TRUE, sumcor=FALSE, lambda=1e-6, verbose=FALSE)` — outputs include `$scoreX1`, `$scoreX2`.

## Revision experiments (Bioinformatics major revision)

Separate workflow: `snakemake -s workflow/Snakefile_revision --cores 16 -p` (config `config/config_revision.yaml`, code `src/revision/`, outputs `output/revision/` and `plot/Figures/revision/`). It never writes to the Figure 2 outputs. Manuscript-facing summary: `docs/revision_summary.md`; detailed report: `docs/revision_simulation_summary.md`; maths: `docs/revision_methods_formulation.md`.

Facts worth knowing before touching it:

- `guidedPLS()` row-standardises `Y`, so column-normalising a one-hot `Y` before the call has no effect. Normalisation variants use the replica `fit_gpls_core()` in `src/revision/methods.R`.
- The cross-association matrix has rank ≤ K−1; the K-th component is numerically arbitrary.
- `guidedPLS(sumcor = TRUE)` errors in v1.2.0 (conda env). The revision workflow uses v1.2.1 from a private library (`output/revision/Rlib`, pinned SHA). The CCA mode returns ± eigenvalue pairs, so k components hold only ⌈k/2⌉ distinct directions; `gcca_pos` is the experiment-side variant that keeps positive eigenvalues only.
- **Metadata-guided CCA is excluded from the revised manuscript** (author decision, 2026-12-09). The workflow still computes it, but `summarize_revision.R` and `plot_revision.R` keep it out of `plot/Figures/revision/` and write its tables and figures to `plot/Figures/revision/archive_guided_cca/`. Do not add CCA experiments or fix the package for this.
- Multi-block PLS is not run (needs paired samples). Metadata-aggregated PCA (`aggpca`, `aggpca_ls`) stays as the comparison method; results where guided-PLS does not beat it are reported as they are.
- The author closed the additional analyses in this repository on 2026-12-09. Do not propose new experiments here.
- Multi-argument Snakemake flags (`--forcerun`, `--rerun-triggers`, `--config`) swallow targets written after them; put targets first.
- With `--config`, put targets before the flag (`snakemake ... <targets> --config seeds="[1]"`).
