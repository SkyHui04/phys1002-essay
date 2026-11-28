# Coding — organised by gate

Scripts are grouped by the gate that produced them. Almost every file runs
standalone; `gate3/selection.py` is a library only, and `_paths.py` is the one
module the gate scripts import to set up `sys.path`.

```
coding/
  _paths.py            puts core/ and coding/ on sys.path (one place, not 16)
  core/                shared machinery — no science decisions
    imf.py             IMF variants, exact F(m_max | M), <m>, N(M)
    pit_core.py        data loading, MC clouds, kernel CDF, PIT, KS; self_test()
  gate2/               data + the accepted test
    extract_tables.py  arXiv LaTeX -> data/*.csv raw tables
    build_dataset.py   dedup, cross-match, inclusion rules -> unified_clusters.csv
    baseline.py        random-sampling cloud, xi(N) ∝ N^-2, fig 1
    pit_test.py        the accepted PIT/KS test, 28 robustness variants
    fig_baseline.py    figures/fig1_baseline
  gate3/               cluster-inclusion selection model
    selection.py       CloudGrid, SelectionLikelihood, Prior, masks, Delta
    gate3_feasibility.py        prior-predictive bound          (~2 min)
    gate3_fit.py                posterior + evidence            (~14 min)
    gate3_evidence_threshold.py monotone-threshold evidence     (~40 s)
    gate3_diagnostics.py        trend tests                     (~10 s)
    gate3_ppcheck.py            mass-binned predictive check
    gate3_recovery.py           calibration + power             (~7 min)
    gate3_xi.py                 xi(M) sensitivity                (~3 min)
    fig_selection.py            figures/fig4_selection
  gate4/               the M_ecl circularity
    counts.py          census grammar + parser -> counts_parsed.csv
    estimator.py       W13 eq. (1)-(3), branch rule, sigma_logM
    gate4_cloud.py     clouds + per-cluster census counts       (~95 s, 5 IMFs)
    gate4_pit.py       M0 / M0' / M1 / M1w / M2                 (~20 s)
    gate4_recovery.py  nulls of published vs corrected statistic (~45 s)
    fig_circularity.py figures/fig5_circularity
  gate5/               hierarchical Bayes: H0 / H1 / H2 / H0-age
    imf_param.py       parametric IMF, bit-identical at (2.35,150)
    engine.py          node grid, conditional densities, interpolation
    models.py          the four likelihoods + frozen priors
    gate5_validate.py  V1-V6: engine reproduces the published PIT   (~4 min)
    gate5_fit.py       dynesty + emcee + Laplace/IS -> evidence      (~25 min)
    gate5_predictive.py   Delta_pp, KS, prior-predictive null        (~2 min)
    gate5_splits.py    mass/catalogue splits, LOO-MAP, collect
    gate5_age.py       age cut vs drift, PIT-vs-age regression
    gate5_recovery.py  MAP parameter recovery under H0 and H2        (~15 min)
    fig_bayes.py       figures/fig6_bayes
```

## Running

Use the project virtualenv — the system `python3` cannot import pandas
(`numpy.dtype` size mismatch):

```bash
.venv/bin/python coding/core/pit_core.py            # self-test, 12 invariants
.venv/bin/python coding/gate2/pit_test.py           # accepted test
.venv/bin/python coding/gate3/gate3_feasibility.py  # ...
.venv/bin/python coding/gate4/counts.py             # circularity gate
```

Any script can be run from the repository root or from its own folder. The
three-line preamble at the top of each gate script exists only to make the flat
imports (`import pit_core`, `import selection`) work; `_paths.py` does the rest.

## Paths

`core/pit_core.py` and `gate2/baseline.py` anchor `ROOT`, `DATA`, `RESULTS` and
`FIG` at `parents[2]`, i.e. the repository root. Moving a script one level deeper
means bumping that index — there is a single place per file and no cwd
dependence.

## Gate map

| gate | question | code | output |
|---|---|---|---|
| 1 | is it novel? | — (literature) | `doc/old-contexts/2-gate1-novelty-memo.md` |
| 2 | does random sampling describe the data? | `gate2/` | `results/gate2/`, `figures/fig1`–`fig3` |
| 3 | can selection explain the high-mass deficit? | `gate3/` | `results/gate3/`, `figures/fig4` |
| 4 | can the \(M_{\rm ecl}\) circularity explain it? | `gate4/` | `results/gate4/`, `figures/fig5` |

`results/` mirrors this layout; see `results/README.md`. The `t8_calibration`
script and its `t8_*.csv` outputs are not in the tree, so those calibration
numbers cannot currently be regenerated; `results/archive/` holds superseded
artefacts that no code reads.
