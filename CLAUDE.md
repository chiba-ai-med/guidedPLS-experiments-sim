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

Evaluation, statistics and figures use the `r-guidedpls` conda env on the dev machine (R 4.5.1, `RANN`, `cluster`, `ggplot2`, `patchwork`, `yaml`; it also holds `guidedPLS` v1.2.0 — do not upgrade it). Since 2026-12-22 the guided-PLS / aggregated-PCA fits use guidedPLS v1.3.1 (see "guidedPLS v1.3.1 migration" below). ARI/NMI are implemented inline in `src/evaluate.R` (no `aricode`/`mclust` dependency).

## guidedPLS API

v1.3.1: `guidedPLS::guidedPLS(X1, X2, Y1, Y2, k, cortest=FALSE, fullrank=TRUE, sumcor=FALSE, lambda=1e-6, verbose=FALSE, solver=c("auto","qr","svd","irlba"))` — outputs include `$scoreX1`, `$scoreX2`; `$res$d` holds only the first k singular values. `guidedPLS::aggrPCA(X1, X2, Y1, Y2, k, proj=c("unit","ls"))` — needs an uncentred 0/1 `Y` and stops if k exceeds the numerical rank (K − 1).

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

## Final check for the revised manuscript (2026-12-22)

- Record: `docs/final_revision_v131.md` (adopted figures and numbers, caption / Methods / Results drafts). Checks: `bash src/final/run_checks.sh` (no fits; base R + poppler), results in `plot/Figures/final_revision_v131/`.
- Figure 2a–c stay as they are; the layout proposals in `docs/figure2_review_notes.md` are not implemented. The cost figure is `plot/Figures/revision/FigR4_cost` (v1.3.1); "R4" is a repository-internal name.
- Counting: 680 revision inputs use only seeds 1–20 and 640 are numerically distinct (D at noise 0.4 / 0.8 equals B/C `balanced`). Do not call them independent data sets.
- R's `pdf()` writes "-" as U+2212 and does not embed Helvetica; the figure PDFs have both properties (not changed).

## guidedPLS v1.3.1 migration (2026-12-22)

- Config `config/config_v131.yaml`; code `src/v131/`, `src/revision/run_methods_v131.R`, `workflow/v131_common.smk`, `workflow/revision_v131.smk`; record `docs/v131_migration.md`; comparison tables `plot/Figures/v131_migration/`; pre-migration figures and tables `plot/Figures/archive_pre_v131/`.
- Recomputed with v1.3.1: Figure 2 guided-PLS conditions (60 fits, `solver = "qr"`), revision `gpls` / `aggpca` / `aggpca_ls` at `k_rule = "Km1"` (5,220 fits), cost experiment E. Everything else (paired PLS, `gpls_sqrt`, `gpls_mean`, `k_rule = "K"`, spectrum / rank / component tables, guided-CCA) is the 2026-12-08/09 result, read from `output/{analysis,evaluation,revision}/`. Those directories are inputs now: never delete or regenerate them, and never force a full rerun.
- New results go to `output/v131/` (may be a symlink to another disk). The fit rules have `container: ghcr.io/rikenbit/guidedpls:e6c1678`; without `--use-singularity` they use the private library `output/v131/Rlib`. The formal run used the container (R 4.7.0, OpenBLAS 0.3.32); the dry-run is clean only with the same `--use-singularity ... --config v131_container=<sandbox>` options, because Snakemake treats a different container image as a changed software environment.
- `src/revision/common.R` and `methods.R` are inputs of `rev_tiny_test`; editing them makes Snakemake want to rerun all v1.2.1 fits. Put new code elsewhere.
- `plot/Figures/revision/archive_guided_cca/` and `plot/Figures/archive_fig2_k5/` are frozen; `rev_summarize` writes the CCA tables to a scratch directory and `rev_figures_with_gcca` is not part of `rule all`.
- Component signs depend on the solver and on the BLAS build (old vs v1.3.1, and container vs private library differ). Compare scores with one sign per component shared by X1 and X2 (`src/v131/compare_helpers.R`).
