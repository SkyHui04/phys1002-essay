# Gate 3 results: Cluster-inclusion selection

Start with [`selection_feasibility.csv`](selection_feasibility.csv) for the prior-predictive check and [`selection_evidence_threshold.csv`](selection_evidence_threshold.csv) for model evidence under progressively stricter selection constraints. The key distinction is whether the model favours including clusters with higher maximum stellar masses throughout the sample: the tested monotone thresholds do not reproduce the observed median high-mass deficit.

The other CSVs cover model fits, posterior summaries, covariate trends, recovery, predictive checks, and sensitivity to the assumed cluster population. The `.npz` files store prior draws, posterior samples, and null simulations. See the [Gate 3 scripts](../../coding/gate3/README.md) for the corresponding analyses.
