# Gate 5 results: Bayesian model comparison

- [`evidence.csv`](evidence.csv) and [`posterior.csv`](posterior.csv) summarise the primary model fits.
- [`splits.csv`](splits.csv) compares models by cluster-mass range. The other `splits_*.csv` tables provide additional sample and catalogue comparisons.
- [`predictive.csv`](predictive.csv) records the predictive checks used to assess whether the models reproduce the observed deficit; [`age.csv`](age.csv) covers the separate age-trend analysis.
- [`loo.csv`](loo.csv), [`prior_sensitivity.csv`](prior_sensitivity.csv), [`validation.csv`](validation.csv), and [`recovery_summary.csv`](recovery_summary.csv) document diagnostics and sensitivity checks. The `.npz` files contain numerical fit and diagnostic arrays.

The full age-cut sample favours a cluster-mass-dependent IMF upper limit. In the high-mass subset it is effectively tied with universal-IMF random sampling, and none of the tested models meets the high-mass predictive criterion. See the [Gate 5 scripts](../../coding/gate5/README.md) for how these outputs were generated.
