# Gate 3 — the selection model

*Status: **complete**, 2026-11-18. Verdict: selection does not explain the
deficit; the deficit requires the opposite sign. Memo:
`contexts/1-gate3-selection-model.md`.*

## Objective

Decide whether **cluster-inclusion selection** can account for the high-mass
\(m_{\max}\) deficit, and quantify how much of the deficit is *identifiable*
rather than merely *absorbable* by a flexible selection function.

Without this, H0 (random sampling) and H3 (random sampling + selection only) are
indistinguishable, and the headline "random sampling rejected" is unfalsifiable
against the obvious objection. The deliverable is an **identifiability map**,
not a verdict.

## What already exists (do not re-derive)

- `coding/core/imf.py` — IMF variants, exact \(F(m_{\max}|M)\).
- `coding/gate2/baseline.py` — W13 random-sampling cloud, \(\xi(N)\propto N^{-2}\).
- `coding/gate2/pit_test.py` — PIT + KS, 28 robustness tests, all \(p<10^{-3}\).
- 127 W13 clusters (+77 M&C); 55 with \(M_{\rm ecl}>10^{3}\,M_\odot\) carry the verdict.
- Deficits: median \(u=0.08\); observed/predicted \(m_{\max}=0.46\) (0.34 dex).

Note: `contexts/0-condensed-context.md` claims a `coding/core/pit_core.py` shared
engine exists, and a stale `__pycache__/pit_core.cpython-310.pyc` is present, but
the source file is **missing**. Step 0 restores it.

*(2026-11-20: `coding/` was reorganised by gate into `core/`, `gate2/`, `gate3/`.
Paths throughout this plan have been updated; the analysis and all outputs are
unchanged — `pit_summary.csv`, `pit_robustness.csv` and `selection_trends.csv`
regenerate byte-identically.)*

## Design decisions (to be confirmed with author)

1. Sample: W13 primary (has age + distance); M&C has neither, so it can only be a
   consistency check — it also tops out at \(M_{\rm ecl}=1029\,M_\odot\) and
   therefore cannot carry the high-mass verdict at all.
2. Selection enters the **joint** likelihood with its normalisation, not as a
   weight on observed points. That is the only way H0 and H3 differ.
3. Headline result is a **prior-predictive feasibility bound** (cheap, robust),
   with a full posterior fit as confirmation. Rationale: an unbounded logistic
   can absorb any deficit; the question is whether a *plausible* one can.

## The model

Observed state \(s_i = (\log m_{\max}, \log M_{\rm ecl}, \log t, \log d)\).

Unselected density (from the RS cloud, Gaussian kernel in \(\log M_{\rm ecl}\),
bandwidth 0.249 dex, as in the accepted test):

\[
p_0(m_{\max}, M_{\rm ecl}\mid\theta) = p_0(m_{\max}\mid M_{\rm ecl};\theta)\,\xi(M_{\rm ecl})
\]

Cluster-inclusion selection, logistic in standardised covariates:

\[
P_{\rm sel}(s\mid a) = \sigma\!\left(a_0 + a_m x_m + a_M x_M + a_t x_t + a_d x_d\right),
\qquad x = \frac{\log_{10}(\cdot) - \mu}{\sigma}
\]

with standardisation fixed **before** fitting to the unselected cloud, not to the
data, so that \(a\) stays interpretable.

Selected likelihood:

\[
\mathcal{L}(a,\theta) = \frac{\prod_i P_{\rm sel}(s_i|a)\,p_0(m_i|M_i;\theta)}
{\left[\iint P_{\rm sel}\,p_0\,p(M)\,{\rm d}m\,{\rm d}M\right]^{n}}
\]

The denominator is a fixed 2-D grid integral; it is what makes selection and the
sampling model compete. \(p(M)\) is taken as the empirical \(\xi(M)\) of the
compilation and its choice is varied as a systematic.

H0 is the nested point \(a=0\), so the Bayes factor is obtained by the
Savage–Dickey density ratio, cross-checked against grid quadrature.

Physical sign priors, stated in advance:

| coefficient | expected sign | reason |
|---|---|---|
| \(a_m\) | \(>0\) | brighter/more massive star is easier to classify |
| \(a_M\) | free | rich clusters are rarer but better studied |
| \(a_t\) | \(<0\) | O stars die; older clusters harder |
| \(a_d\) | \(<0\) | flux-limited |

A fit that needs \(a_t>0\) or \(a_d>0\) to absorb the deficit is absorbing it with
an **unphysical** selection function — that is a result, not a nuisance.

## Steps

### Step 0 — restore the shared engine and verify no regression
- [x] Write `coding/core/pit_core.py`: data loading, kernel CDF, PIT, KS summary,
      seeded MC helpers, `self_test()`.
- [x] Refactor `pit_test.py` to import it; **no numerical change**.
- [x] Acceptance: `pit_summary.csv` and `pit_robustness.csv` regenerate with
      identical values (diff vs `results/regression_anchor/`), `self_test()` passes.

### Step 1 — pre-register the analysis
- [x] `doc/gate3-preregistration.md`: model, priors, falsification criteria,
      and the exact numbers that would count as "selection can explain it".
- [x] Written **before** any fit output is looked at. Feeds note §D.
- [x] Amendments logged in §9 (monotone decision rule; null calibration; M3 via
      prior mass; post-hoc diagnostics).

### Step 2 — unselected 2-D density on a grid
- [x] `coding/gate3/selection.py`: build \(p_0(\log m_{\max},\log M_{\rm ecl})\) on a
      grid from the cached RS cloud; check it reproduces the existing
      marginal PIT (regression anchor: \(\Delta\) 0.079 → 0.081; 69% → 69.1%).
- [x] Marginalise over the \(\xi(N)\) choice and the kernel bandwidth.

### Step 3 — prior-predictive feasibility bound (headline)
- [x] Draw \(a\) from the prior; compute the induced median \(u\) in the
      \(M_{\rm ecl}>10^{3}\) bin; report the 5–95% envelope.
- [x] Acceptance: a single number "the most a plausible selection function can
      move median \(u\) at high mass is X, observed is 0.08".
      → **X = 0.50** (5th percentile, monotone thresholds, all \(\tau\));
      need not stop there: not a selection effect.

### Step 4 — posterior fit and Bayes factor
- [x] Sampler: `emcee` (installed in `.venv`), 4 coefficients.
- [x] Savage–Dickey BF(H3:H0) + quadrature cross-check; convergence (ESS
      \(>3\times10^{4}\), three estimators agree to \(\le0.1\) in \(\ln Z\)).
- [x] Posterior sign check: \(a_m<0\) everywhere, \(P(a_m>0)<3\times10^{-5}\).
- [x] Repeat under prior widths \(\tau\in\{0.5,1,2\}\) → identifiability map.
- [x] Extra: monotone-threshold evidence (`gate3_evidence_threshold.py`), the
      number the verdict actually rests on.

### Step 5 — residual trend diagnostics (independent of the fit)
- [x] Partial correlations of \(u_i\) with \(\log d\), \(\log t\), \(\log M_{\rm ecl}\)
      controlling for the others; Spearman + bootstrap CI.
- [x] Binned \(u\) in distance and age. Predicts: if selection drives the deficit,
      it must grow with distance and age.
- [x] Result: \(M_{\rm ecl}\) \(-0.48\), distance **+0.24** (wrong sign), age n.s.
      No monotone steepening in either tertile set.

### Step 6 — injection–recovery (also serves remaining task 4)
- [x] Simulate catalogues with known \(a\) and known sampling model; recover
      \(a\) and the BF; confirm the pipeline can detect selection when present.
- [x] Acceptance: unbiased \(a\) within stated tolerance; BF recovers the truth.
      → power confirmed (\(a_m=+1.5\) → 1.41–1.63, BF \(10^{16}\)–\(10^{23}\);
      null bias \(5/50/95=-0.71/-0.35/+0.25\); attenuation measured, so
      magnitudes are lower bounds).

### Step 7 — figure and tables
- [x] `figures/fig4_selection.pdf/png`: (a) prior-predictive envelope vs observed
      median \(u\); (b) posterior on the physically-relevant coefficients;
      (c) identifiability map BF vs prior width.
- [x] `results/gate3/selection_feasibility.csv`, `selection_posterior.csv`,
      `selection_bf.csv`, `selection_trends.csv`, `selection_recovery.csv`,
      `selection_ppcheck.csv`, `selection_xi.csv`,
      `selection_evidence_threshold.csv`.

### Step 8 — memo and integration
- [x] `contexts/1-gate3-selection-model.md`: what was done, numbers, what it
      permits the paper to claim, and what it forbids.
- [x] Update `contexts/0-condensed-context.md` §1/§2/§3/§4.
- [x] Update this plan, then report.

## Explicit non-goals for Gate 3

- The circularity repair (rebuilding \(M_{\rm ecl}\) from star counts) is task 2;
  Gate 3 only tests whether selection *alone* suffices, and must say so.
- No H1/H2 fitting here, beyond making `p_θ` pluggable.
- No LaTeX prose until the numbers exist.

## Decisions (author, 2026-11-18)

1. **Scope:** code + results + memo. No LaTeX prose in this pass.
2. **Sampler:** `pip install emcee` into `.venv`.
3. **Sample:** W13 only; M&C is a sanity note, never carriers of the verdict.
4. **Priors:** generic standardised \(N(0,\tau^2)\), \(\tau\in\{0.5,1,2\}\) as the
   identifiability map. Hunt+2026 is *not* used as a numeric anchor.

## Execution log

- [x] Step 0 — engine restored, regression clean (`pit_summary/robustness/weidner2013`
      byte-identical; self-test 12/12)
- [x] Step 1 — pre-registration written (+ §9 amendments)
- [x] Step 2 — grid density (anchors 0.081, 69.1%)
- [x] Step 3 — feasibility bound (5th pct 0.50; P(Δ≤0.081)=0.000)
- [x] Step 4 — fit + BF (a_m<0 all τ; threshold BF ≤0.05)
- [x] Step 5 — trend diagnostics (mass −0.48, distance +0.24 wrong sign)
- [x] Step 6 — injection–recovery (power OK, null bias −0.35, attenuation)
- [x] Step 7 — figure 4 + 8 result tables
- [x] Step 8 — memo + context update

Total compute ≈ 27 min (fit 14, recovery 7, xi 3, feasibility 2, rest <1).
Reproduction order: `contexts/1-gate3-selection-model.md` §7.

## Numerics bugs found and fixed (do not reintroduce)

1. CDF bin off-by-one (used the upper edge) — Δ read 0.117 instead of 0.081.
2. Double kernel smoothing in `cond_cdf` — Δ read 0.11 with an excess low tail.
3. Evidence normalisation divided by the grid volume fraction, which is wrong
   for a Gaussian prior — inflated physical BFs by 2–7×.

Each was caught by an independent anchor, not by the fit looking plausible.

## Findings (final)

1. `a_m > 0` can only *raise* Δ; physical selection cannot produce a deficit.
2. Every prior draw that reaches Δ = 0.081 has an inverted slope, at some
   observed cluster (`frac_explaining_with_inverted_slope = 1.0`, all models/τ).
   Restricting to genuine thresholds makes the family empty: 5th percentile 0.50,
   `P(Δ≤0.081) = 0`, monotone prior mass \(2.5\times10^{-6}\) for M3.
3. Posterior: `a_m` −2.37 (τ=0.5) to −3.65 (τ=2); \(P(a_m>0)<3\times10^{-5}\).
   The posterior *can* reach Δ≈0.10, but only by asserting that a cluster with a
   100 M☉ star is several times less likely to be published than one with 30 M☉.
4. Evidence: symmetric BF \(1.6\times10^{17}\)–\(9.4\times10^{22}\) (needs *some*
   \(m_{\max}\) dependence, not selection); sign-only \(4.9\times10^{-2}\)–\(1.6\times10^{15}\);
   monotone threshold \(0.049\)–\(3.3\times10^{-5}\). The sign-only→threshold gap
   is the inversion, quantified.
5. Trends: u vs log d partial ρ = +0.24 [+0.07, +0.40] — the *opposite* of a
   flux limit; u vs log age −0.16 [−0.34, +0.04], n.s.; u vs log M_ecl −0.48
   [−0.61, −0.32], so the deficit is a mass effect.
6. M&C median u = 0.877 (p = 2e-19) is a **low-mass** effect: 0.964 below
   \(10\,M_\odot\), 0.778 at 10–100, 0.487 at 100–1000, one cluster above \(10^3\).
   It cannot test the high-mass deficit. *(Corrected 2026-11-20 after a
   literature cross-check: the earlier "reverses sign → mass-definition offset"
   reading is withdrawn. M&C's own documented target selection, i.e. \(a_m>0\),
   explains the low-mass excess — the same sign logic as the main result.)*
7. Calibration: null a_m 5/50/95 = −0.71/−0.35/+0.25; real −3.21 is 0/20 at or
   below. Power OK; anti-selection attenuated, so |a_m| is a lower bound.
8. The fitted model fails a mass-binned check at 100–1000 M☉ (0.354 obs vs
   0.24–0.25 pred) — absorbing the deficit breaks the low-mass agreement.

**Consequence for the paper.** H3 is dead: selection cannot carry the median
deficit. The required sign (\(M_{\rm ecl}\) too large for the observed
\(m_{\max}\)) is shared by IGIMF/optimal sampling, dynamical ejection and the
\(M_{\rm ecl}\) circularity, so Gate 3 rules out selection without choosing
among them. Task 2 (the circularity) is the blocking item and inherits a concrete
prediction, but it is not the only live explanation — the memo's §5.1 states this
explicitly.

