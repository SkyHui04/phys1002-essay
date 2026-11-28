# Gate 4 — Quantify the circularity (working plan)

*Task: remaining-task 2 of `contexts/0-condensed-context.md` §4.*
*Started 2026-11-24. This file is the live plan; update §9 after every step.*

---

## 1. Question and scope

`M_ecl` is not measured for most clusters. Weidner+2013 derive it from an observed
star count in a stated mass interval, using a canonical IMF:

    M_ecl = N_obs(>m_lo) * <m>_IMF / f_IMF(m_lo, m_hi)          (count branch)
    M_ecl = M_obs(>m_lo)  / f_mass_IMF(m_lo, m_hi)              (mass branch)

The accepted test (`coding/gate2/pit_test.py`) conditions on that *derived*
`M_ecl`, while the Monte-Carlo null `F(m_max | M_ecl)` is built with `M_ecl` =
the **true** cluster mass. Data and model therefore condition on different
variables, and the null is only exact if `M_ecl` were measured. The question:

> How much of the high-mass deficit (median `u` = 0.079 at `M_ecl > 1e3`,
> observed/predicted `m_max` = 0.46) survives once the W13 estimator is applied
> to the model as well as to the data?

Scope decisions taken with the author (2026-11-24):

| decision | choice |
|---|---|
| method | **deterministic re-derivation** per cluster + propagation into the PIT (not a new hierarchical model) |
| recipe variants | decided after reading W13: count branch **and** mass branch, plus one bounded-range variant |
| deliverable | full gate-4 package (prereg doc, code, results, figure, memo, READMEs) |
| decision rule | pre-registered before the test is run |
| runtime | main run < ~10 min |

Out of scope (explicitly): a full H1/H2 hierarchical fit (task 3), optimal
sampling, age modelling (task 5). The H1-truth version of the circularity is
addressed only as a labelled diagnostic (§7, T3).

---

## 2. What the circularity can do — two mechanisms, opposite signs

Read W13 §2 and Appendix A (`data/raw/1306.1229/WKP_IMFpropornot_astroph.tex`
lines 114, 318, 658–679). Two effects are present and they are **not** the same
sign. Pre-registering a direction would be dishonest, so the plan is to measure
both.

**E1 — the conditioning variable is noisy (attenuation).**
`M_ecl,inferred` is a noisy proxy for the true mass. Conditioning on a noisy
regressor attenuates the `m_max`–`M` relation; at the top of the mass range the
expected `m_max` is pulled toward the mean, i.e. `Delta` falls. Size scales as
`tau^2/(sigma_x^2 + tau^2)` with `tau` the estimator noise (0.03–0.15 dex) and
`sigma_x ~ 1.5 dex` — expected to be small, but it must be measured, not assumed.

**E2 — the count is the response's sibling (selection on the response).**
For a high counting threshold (`N(>4)`, `N(>10)`), `N_obs` is drawn from the
same high-mass tail that produced `m_max`. A cluster with an unusually low
`m_max` for its true mass also has a low `N_obs`, hence a low inferred
`M_ecl`: the point moves *along* the relation, which pushes `Delta` **up**.

Which dominates is an empirical output. The pre-registered decision is therefore
about **magnitude**, not sign. If the correction *raises* `Delta`, that is a
stronger result for the paper (the circularity cannot manufacture the deficit and
the observed deficit is a lower bound), and the memo must say so.

---

## 3. Design

### 3.1 Estimator, per cluster, from the published table

`data/weidner2013_table4.csv: n_stars_raw` is the column W13 point at
("the numbers of stars above or within certain mass limits"). 112 distinct
strings, 102 rows with content, grammar:

| form | example | meaning | branch |
|---|---|---|---|
| `N > lo` / `N >= lo M_` | `23 >= 5 M_` | N stars above lo | count |
| `N +- e > lo` | `15 +- 5 > 4` | as above, with error | count |
| `N > lo / M > lo2` | `238 > 0.3 / 5 > 3` | two counts | count (disambiguate, §3.3) |
| `N (lo - hi)` | `42 (6 - 12)` | N stars in a bounded range | count, bounded |
| `N +- e (lo - hi)` | `140 +- 10 (0.2-1.0)` | as above, with error | count, bounded |
| `MASS M_ > lo` | `583 M_ > 1.6` | **mass** above lo, not a count | mass |
| `A - B > lo` | `400 - 500 > 1` | count known to a range | count, midpoint |
| `-` | 25 rows | no census → literature `M_ecl` | literature |

Parsing is mechanical, written to `results/gate4/counts_parsed.csv`, one row per
cluster with `N, sigma_N, m_lo, m_hi, branch, source_string`, and **auditable**:
the memo quotes the parser's own counts of each grammar form.

### 3.2 The estimator constant

For IMF variant `v` and range `[m_lo, m_hi]`:

    c_v(m_lo,m_hi) = <m>_v / [ Phi_v(m_hi) - Phi_v(m_lo) ]        (count branch)
    d_v(m_lo,m_hi) = 1 / [ (M_frac)_v(m_lo..m_hi) ]              (mass branch)

with `Phi` and `<m>` from `coding/core/imf.py` (continuity-normalised, already
validated against W13 Table 1). Mass branch uses the mass fraction above `m_lo`
rather than the number fraction — that is the difference between the two
branches and is why `NGC 637` (583 M_sun above 1.6) is not a 583-star cluster.

### 3.3 Validation of the estimator — this is a gate, not a formality

For every cluster with a parsed census, compare `c_v N` with the tabulated
`M_ecl`. Pre-registered tolerance: **|log10(ratio)| <= 0.15 dex**. Spot checks
already run (kroupa2002): DBSB 48 0.91, DBSB 177 1.02, FSR 734 1.02, Stock 16
0.92, vdB 80 1.06, Berkeley 86 1.10, CC01 1.13, Pismis 5 1.08 — i.e. the recipe
is recovered. Failures seen so far are all explainable: NGC 637 is the mass
branch (ratio 4.13 as a count), FSR 761 and RCW 36 are inconsistent, Cha I
whole-field is 1.31.

Branches per cluster, decided by the parser, never by the fit:

- **estimator branch** — ratio within 0.15 dex → `M_ecl` is a deterministic
  function of `N_obs`, and the model must reproduce that (`M_inf = c_i N`).
- **literature branch** — no census, or census inconsistent → `M_ecl` is an
  independent literature value; the baseline conditioning (`M_true`) is correct.
- For `A > lo / B > lo2` rows, choose the count whose implied `M_ecl` is closest
  to the tabulated one; if neither is within 0.15 dex → literature branch. This
  rule is fixed now and applied mechanically.

Reported both ways: the full 127-cluster sample (mixed) and the
estimator-branch-only subsample (circularity applies to all of it).

### 3.4 The three tests

**T0 — guard.** Reproduce `Delta_base = 0.079` (n=55, `M_ecl > 1e3`) from the
cached cloud. Acceptance: |Delta - 0.079| < 0.005.

**T1 — per-cluster re-derivation + error propagation (the author's chosen
method, applied to the data side).** Replace `M_ecl` by the re-derived value
(identical where validated, by construction) and replace the single global
bandwidth with a per-cluster `sigma_i` built from W13's own error recipe:
`M_lo = 0.5 (M_inf - c sigma_N)`, `M_hi = 2 (M_inf + c sigma_N)` (50%
contamination low, all-binary high), `sigma_i = 0.5 (log10 M_hi - log10 M_lo)`.
Heteroscedastic kernel. Report `Delta`, KS `p`, and the per-cluster bandwidth
distribution. Purpose: show the result is not an artefact of the single
bandwidth — Gate 2 already scanned 0.15–0.35 dex, this makes the choice
cluster-specific.

**T2 — estimator-consistent null (the decisive number).** For each observed
cluster `i` in the estimator branch, build the model's own `M_inf` from the
*simulated* star lists using cluster `i`'s own `(m_lo, m_hi, branch)`, then

    u_i^corr = F_model( m_max,i | M_inf = M_ecl,i ; sigma_i )

i.e. condition on the same variable the observer conditioned on. Literature
branch clusters keep the baseline `F`. Then `Delta_corr = median(u^corr | M_ecl
> 1e3)` and `f_explained = (Delta_corr - Delta_base)/(0.5 - Delta_base)`.

Self-consistency: under H0 the corrected `u` must be uniform. Verified by
generating synthetic catalogues from the same cloud with the observed
`(m_lo, m_hi)` mix and running the identical pipeline (§6).

**T3 — IMF-mismatch diagnostic (labelled diagnostic, not a model comparison).**
Generate the cloud under `kroupa2001_4seg` (top-light above 1 M_sun, the only
non-standard shape in `imf.VARIANTS`) and under `kroupa2001`, infer `M_ecl`
with `kroupa2002`, and measure `Delta`. This bounds how much deficit a *wrong
IMF assumption inside the estimator* can manufacture. It is **not** a test of
H1: optimal sampling is a different sampling law (task 3), and the memo must say
so. Include `kroupa2002_m0.1` as a second mismatch because the mass range
(0.01 vs 0.1 lower limit) is the other convention difference that feeds the
estimator.

### 3.5 Statistic and decision rules (fixed before running T2/T3)

Primary statistic, unchanged from Gate 2/3:

    Delta = median( u | M_ecl,tot > 1e3 M_sun ),  n = 55,  M_ecl,tot = tabulated

Under H0 with 55 clusters, `Delta` has median 0.5 and sd 0.066 (analytic) —
confirmed by the recovery run.

| outcome | criterion |
|---|---|
| **circularity explains the deficit** | `Delta_corr >= 0.434` (0.5 - 1 sd) **and** KS `p(u_corr) > 0.05` |
| **circularity cannot explain it** | `Delta_corr <= 0.25` (recovers <= 40% of the 0.42 deficit) **and** the recovery-calibrated 95% interval of `Delta_corr` excludes 0.434 |
| **degenerate** | otherwise — publish `f_explained` with its interval, no verdict |

`f_explained` is reported for every variant. If T2 moves `Delta` *up*, the
"cannot explain" branch is automatic and the memo states that the circularity
works against the signal.

### 3.6 Pre-registered diagnostics

- Per-cluster `u_corr - u_base` vs `m_lo`: if E2 dominates, the shift must grow
  with the counting threshold; if E1 dominates, it must not.
- Split by branch (estimator vs literature) and by `low_error`.
- `Delta_corr` for `M_ecl > 300` as well as `> 1e3` (where the deficit is
  absent, the correction must not create one).
- All 4 primary IMF conventions; the adopted one is `kroupa2002`.
- Seeds fixed; cloud seed 20261110, identical to `gate2/baseline.py`, so T0 is a
  true regression.

---

## 4. Deliverables

```
doc/gate4-preregistration.md          decision rules + amendments (§9 style)
coding/gate4/counts.py                parse n_stars_raw -> counts_parsed.csv
coding/gate4/estimator.py             c_v, d_v, per-cluster sigma_i, branches
coding/gate4/gate4_cloud.py           cloud with per-cluster threshold counts
coding/gate4/gate4_pit.py             T0, T1, T2, T3 -> results/gate4/*.csv
coding/gate4/gate4_recovery.py        H0 calibration + known-truth power
coding/gate4/fig_circularity.py       figures/fig5_circularity.{pdf,png}
results/gate4/*.csv                   counts_parsed, estimator_validation,
                                      pit_circularity, delta_null, recovery
results/cache/rs_counts_<imf>.npz     regenerable, ~5e5 clusters
contexts/2-gate4-circularity.md       memo: numbers + what they license
README updates                        coding/, results/, data/ if needed
```

---

## 5. Step sequence, with acceptance criteria and runtime

| # | step | acceptance | est. |
|---|---|---|---|
| 1 | scaffolding: dirs, `_paths` import pattern, module stubs | imports clean | 5 min |
| 2 | `counts.py`: grammar + parser + `counts_parsed.csv` | all 112 distinct strings classified; 0 unparsed non-`-` rows; manual audit of 10 random rows | 30 min |
| 3 | `estimator.py`: `c_v`, `d_v`, branch assignment, `sigma_i`; `estimator_validation.csv` | >= 70% of census rows within 0.15 dex under `kroupa2002`; every failure named | 20 min |
| 4 | **write `doc/gate4-preregistration.md`** (before any T2/T3 number exists) | decision rules §3.5 frozen | 20 min |
| 5 | `gate4_cloud.py`: counts on the threshold grid, same seed/chunking | `mass`, `mmax` match `rs_cloud_kroupa2002.npz` to 1e-6 | 25 min |
| 6 | `gate4_pit.py` T0 + T1 | T0 guard passes; T1 `Delta` and per-cluster sigmas written | 20 min |
| 7 | `gate4_pit.py` T2 | `Delta_corr`, `f_explained`, per-cluster shifts written | 30 min |
| 8 | `gate4_recovery.py`: H0 calibration + injected truth | H0 `Delta` 5/50/95 brackets 0.5; power demonstrated | 30 min |
| 9 | T3 mismatch diagnostic | `Delta` under each (truth, inference) pair | 20 min |
| 10 | `fig_circularity.py` | fig 5, 3 panels, readable at 1-column width | 25 min |
| 11 | memo `contexts/2-gate4-circularity.md` | every number traceable to a CSV; claim limits stated | 30 min |
| 12 | READMEs + regression check | all scripts rerun clean; run order documented | 15 min |

Total ≈ 4 h of work, < 10 min of compute for the main run (cloud generation
dominates). Well inside the "long task" envelope.

---

## 6. Risks and fallbacks

| risk | mitigation |
|---|---|
| parser mis-reads a range → wrong `c_i` | validation gate §3.3 catches it; failures fall back to the literature branch, never to a guess |
| cloud regeneration does not reproduce the cached `(mass,mmax)` | T0 fails loudly; fall back to storing counts *alongside* a fresh cloud and re-deriving `Delta_base` from it, documenting the difference |
| `M_inf` has zeros (N(>lo)=0) for high thresholds | kernel weight → 0 at `-inf`; explicitly excluded and counted |
| T2 shows no movement | that is a result, not a failure: "the estimator-consistent null is unchanged; the deficit is not a circularity artefact". Memo must not overstate it |
| T3 needs optimal sampling to be meaningful | out of scope; labelled diagnostic only, stated in memo and prereg |

---

## 7. What this gate can and cannot license

Can: a quantitative statement of how much of the 0.42-unit `Delta` deficit is
reproduced when the model is observed with the same estimator as the data, for
the count and mass branches, with per-cluster errors.

Cannot: a test of H1 vs H0 through the circularity (needs optimal sampling);
a claim that `M_ecl` is unbiased (it is not, in either branch); any statement
about age (task 5).

---

## 8. Progress log

| step | status | note |
|---|---|---|
| 0 | done | context read; W13 §2/App. A read; clarification round answered |
| 1 | done | `coding/gate4/` created; `imf.mass_fraction()` added (additive) |
| 2 | done | 112/112 cells classified, 0 unparsed; 13 rows no census; 3 double counts; 2 mass rows |
| 3 | done | 104/114 reproduced ≤0.15 dex (91%); estimator 104, literature 23; high-mass bin 51/4; median sigma 0.301 dex |
| 4 | done | `doc/gate4-preregistration.md` frozen before any Δ_corr |
| 5 | done | `rs_counts_kroupa2002.npz`, 18.5 s, bit-identical to `rs_cloud_kroupa2002.npz` |
| 6 | done | T0 guard reproduces Δ=0.0792, n=55; M0′ Δ=0.1424; per-cluster sigmas written |
| 7 | done | M1 Δ=0.1712, f=0.22; M1w Δ=0.0978, f=0.04; bootstrap [0.108,0.203]; all 4 conventions ≤0.225 |
| 8 | done | corrected null [0.388,0.487,0.613] brackets 0.5; published null 0.427; power 1.00; 45 s |
| 9 | done | mismatch: 4seg Δ=0.319, m0.1 Δ=0.172 (M1) — labelled diagnostic |
| 10 | done | `figures/fig5_circularity.pdf/.png`, 3 panels, checked at 200 dpi |
| 11 | done | `contexts/2-gate4-circularity.md`, every number traced to a CSV |
| 12 | done | coding/results READMEs, condensed-context index, full rerun clean |

## 9. Amendments

*(append here; never rewrite an earlier entry)*

1. **2026-11-24, after step 8.** §6.5's "bracket 0.5" requirement is read as
   applying to the corrected statistic (it does: 0.388–0.613). The published
   statistic's null is 0.427, and that offset is the measured effect, not a
   failure. Logged as A1 in `doc/gate4-preregistration.md` §9.
2. **2026-11-24, during step 8.** Fixed a bandwidth mismatch in the recovery
   script (quantiles drawn with σ_i, evaluated with 0.249). Corrected null moved
   0.446 → 0.487. No verdict ever used the buggy value. Logged as A2.
3. **2026-11-24, after step 8.** Added `M1_fixed_bw` to separate the estimator
   from the bandwidth change (Δ 0.098 vs 0.171). Post-hoc diagnostic, labelled;
   decision rules unchanged. Logged as A3.
