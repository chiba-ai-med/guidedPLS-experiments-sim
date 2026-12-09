# Metadata-guided CCA: archived results (not used in the revised manuscript)

Metadata-guided CCA was evaluated in the revision simulations but is **not** one of the compared methods in the revised manuscript (author decision, 2026-12-09). The reasons are in `docs/revision_simulation_summary.md`, section 7.1. Nothing was deleted; the results are kept here, apart from the tables and figures intended for the paper.

| Content | Files |
|---|---|
| Tables, guided-CCA rows only (same columns as `../tables/`) | `tables/*.tsv`, `tables/metrics_per_seed.tsv.gz` |
| Figures that include guided-CCA next to the other methods | `FigR1_granularity`, `FigR2_imbalance`, `FigR3_metadata_quality`, `FigR4_cost`, `FigS_*` (PDF and PNG) |
| Sensitivity to the regularisation parameter λ | `FigS_cca_lambda`, and the `gcca_pos_l*` rows of `tables/summary.tsv` |

Methods (column `method`):

- `gcca`: `guidedPLS::guidedPLS(sumcor = TRUE, lambda = 1e-6)`, package v1.2.1, called as is.
- `gcca_pos`: the same generalised eigenproblem, keeping positive eigenvalues only (experiment-side code, `fit_gcca_pos()` in `src/revision/methods.R`).
- `gcca_pos_l0.01`, `gcca_pos_l1`, `gcca_pos_l100`: `gcca_pos` with λ = 0.01, 1, 100.

In `tables/paired_differences.tsv` the BH adjustment was done over all methods, including the non-CCA ones (the values are the same as before guided-CCA was separated out). In `../tables/paired_differences.tsv` it is done over the methods kept for the paper.

The workflow still computes guided-CCA. `rev_summarize` writes these tables and `rev_figures_with_gcca` draws these figures (`plot_revision.R` in `with_gcca` mode).
