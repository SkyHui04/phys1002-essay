# Data provenance

Everything here is derived from published tables by the scripts in `coding/`.
Nothing is hand-entered.

## Files

| File | Rows | Produced by | Source |
|---|---|---|---|
| `raw/1306.1229/` | — | `curl https://arxiv.org/e-print/1306.1229` | Weidner, Kroupa & Pflamm-Altenburg (2013), MNRAS 434, 84 |
| `raw/0808.4089/` | — | `curl https://arxiv.org/e-print/0808.4089` | Maschberger & Clarke (2008), MNRAS 391, 711 |
| `weidner2013_table4.csv` | 139 | `coding/gate2/extract_tables.py` | W13 Appendix A, Table 4 |
| `maschberger_clarke2008_appB.csv` | 86 | `coding/gate2/extract_tables.py` | M&C 2008 Appendix B |
| `unified_clusters.csv` | 225 | `coding/gate2/build_dataset.py` | both, with duplicate groups and a `keep` flag |
| `duplicates_resolved.csv` | 21 | `coding/gate2/build_dataset.py` | audit trail for the duplicate rule |

## Reproduce

```bash
.venv/bin/python coding/gate2/extract_tables.py     # LaTeX -> CSV
.venv/bin/python coding/gate2/build_dataset.py      # CSV -> analysis table
.venv/bin/python coding/gate2/baseline.py           # Monte Carlo random-sampling cloud
.venv/bin/python coding/gate2/pit_test.py           # the test
.venv/bin/python coding/gate2/fig_baseline.py       # figure 1
```

Use the project virtualenv: the system `python3` cannot import pandas here.
Scripts are grouped by gate under `coding/` — see `coding/README.md`.

`coding/gate2/baseline.py` and `coding/gate2/pit_test.py` cache the Monte Carlo cloud in
`results/cache/*.npz`; delete those to regenerate.

## Conventions

- `M_ecl` is the stellar mass of the cluster in $M_\odot$, as defined by each
  catalogue. W13 extrapolate from the observed population with a canonical IMF;
  M&C 2008 convert membership number with 0.36 $M_\odot$ per star. **The two
  are not on a common scale** (median ratio 0.58 for matched clusters).
- `m_max` is the mass of the most massive star, from spectral type (W13) or
  literature (M&C).
- `age_lo`, `age_hi` bracket the quoted age in Myr; a single value is stored in
  both columns.
- `flags` records `new_in_2013`, `low_error` (the 73-cluster sub-sample with
  <110% errors) and `corrected` (NGC 6530, which W13 re-assigned).
- `keep` is the duplicate-resolution decision. `exclusion_reason` says why a
  row was dropped: `nested_aperture:<region>` or `repeated_measurement`.

## Known issues

1. Fourteen W13 rows have no quoted error on $M_{\rm ecl}$ or $m_{\max}$; they
   are kept and flagged in the analysis, not imputed.
2. Two W13 distances are `?` and one is `0.25 or 0.45`; the parser takes the
   first numeric token, so the distance column is unreliable for those rows.
   Distance is not used in the current model.
3. The `n_stars_raw` and `sp_type` columns are kept as text for auditing; they
   are not parsed into numbers.
