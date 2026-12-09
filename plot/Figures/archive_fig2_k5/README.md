# Figure 2 before the December 2026 revision (k = 5)

Figure 2 and its metrics as they were before the latent dimension was changed from 5 to 4 (`guidedpls_r` in `config/config.yaml`). With K = 5 metadata categories the cross-association matrix has rank 4, so the fifth component was numerically arbitrary. Simulation settings, input data and compared methods are the same before and after.

| File | Content |
|---|---|
| `main/`, `supplementary/Fig2_summary_table.csv` | Figure 2 panels and summary table, k = 5, k-means not seeded (commit `f3484c9`) |
| `metrics_k5_unseeded.csv` | per-seed metrics behind those files |
| `metrics_k5_seeded.csv` | k = 5 with the k-means seeded (only the seed fix applied) |

The current Figure 2 (k = 4, seeded) is in `plot/Figures/main/`. The effect of each change is tabulated in `plot/Figures/supplementary/Fig2_k5_vs_k4_comparison.csv` (`src/compare_fig2_k.R`).
