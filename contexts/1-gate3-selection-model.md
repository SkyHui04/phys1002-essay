# Gate 3 — the selection model

*Completed 2026-11-18. Companion to `doc/gate3-preregistration.md` (the decision
rules, written before any fit, with the amendments logged in its §9) and
`temp/gate3-plan.md` (execution log).*

## 1. What Gate 3 had to decide

The accepted PIT test rejects random sampling for every IMF convention
(28 tests, all \(p<10^{-3}\)), always with observed \(m_{\max}\) **below**
prediction. Without a selection model, H0 and H3 ("selection only") are
indistinguishable, and the rejection is unfalsifiable against the oldest
objection in the literature.

Gate 3 asks: **can a plausible cluster-inclusion selection function absorb the
high-mass deficit** \(\Delta\equiv{\rm median}(u\mid M_{\rm ecl}>10^{3})=0.079\)?

Answer: **no.** Not because the fit is uninformative, but because the data
demand a selection term of the *opposite sign* to any detection threshold, and
the fit then fails a mass-binned predictive check. Details below.

## 2. Two results that need no fit

### 2.1 Selection on covariates alone is exactly irrelevant

The test conditions on \(M_{\rm ecl}\). Any selection function of the form
\(P_{\rm sel}(M_{\rm ecl},t,d)\) is a function of the conditioning variables and
cancels between numerator and normalisation. It therefore leaves the conditional
law of \(m_{\max}\mid M_{\rm ecl}\) untouched, and \(\Delta=0.5\) exactly.

*Consequence.* "We only studied nearby / young / massive clusters" — the
standard observational-bias story — cannot produce a deficit at fixed
\(M_{\rm ecl}\), whatever its coefficients. Only a dependence on \(m_{\max}\)
**given** \(M_{\rm ecl}\) can.

### 2.2 A detection threshold pushes the deficit the wrong way

If selection rises with \(m_{\max}\) (\(a_m>0\): a brighter star is easier to
classify), it truncates the **low** \(m_{\max}\) tail, survivors are biased high,
and \(\Delta\) rises above 0.5. Over the grid: \(a_m=+1\to\Delta=0.615\),
\(+3\to0.705\), \(0\to0.499\), and only \(a_m<0\) lowers it
(\(-1\to0.39\), \(-3\to0.27\)).

The deficit requires \(a_m<0\): clusters with a *low* most-massive star must be
over-represented at fixed \(M_{\rm ecl}\). No detection or publication argument
produces that sign.

## 3. The model

Pre-registered in `doc/gate3-preregistration.md`. Logistic selection in
standardised covariates fixed a priori, entering through its normalisation:

\[
\ln\mathcal{L}=\sum_i\Big[\ln P_{\rm sel}(z_i)+\ln p_0(m_i\mid M_i)-\ln Z_i\Big],
\qquad Z_i=\iint P_{\rm sel}\,p_0\,\xi\,{\rm d}\log M\,{\rm d}\log m .
\]

Conditioning on observed \((t_i,d_i)\) avoids modelling their population
distribution. M1: threshold in \(m_{\max}\). M2: + mass-dependent strength.
M3: + age and distance interactions. \(a_k\sim N(0,\tau^2)\),
\(\tau\in\{0.5,1,2\}\) as the identifiability axis.

Numerical anchors: the grid reproduces the accepted test's
\(\Delta=0.079\) as **0.081**, and "69% below the 1/6 quantile" as **69.1%**.
The three evidence estimators (Laplace, importance sampling, quadrature) agree
to \(\le0.1\) in \(\ln Z\) with ESS \(>3\times10^{4}\).

## 4. Results

### 4.1 Prior-predictive feasibility (no fitting)

Draw \(a\) from the pre-registered prior, predict \(\Delta\) for the 55
high-mass clusters, keep only **monotone thresholds** (non-decreasing in
\(m_{\max}\) at every observed cluster):

| model | \(\tau\) | monotone prior mass | \(\Delta\) 5/50/95 | \(P(\Delta\le0.081)\) |
|---|---|---|---|---|
| M1 | 0.5 | 49% | 0.50 / 0.52 / 0.58 | 0.000 |
| M1 | 1.0 | 50% | 0.50 / 0.53 / 0.63 | 0.000 |
| M1 | 2.0 | 50% | 0.50 / 0.54 / 0.67 | 0.000 |
| M2 | 0.5 | 5.4% | 0.50 / 0.52 / 0.59 | 0.000 |
| M2 | 1.0 | 5.5% | 0.50 / 0.54 / 0.65 | 0.000 |
| M2 | 2.0 | 5.3% | 0.50 / 0.55 / 0.72 | 0.000 |
| M3 | any | \(2.5\times10^{-6}\) | — | — |

The 5th percentile is **0.50**: a monotone threshold never lowers the median
\(u\) at all. M3 has essentially no monotone-threshold prior mass, so the
family that *can* reach the deficit (see §4.2) is empty by construction once the
threshold is required to be a threshold.

Without the monotonicity requirement, the sign-only prior reaches
\(\Delta=0.081\) — but **100%** of those draws do so with a negative effective
slope somewhere in the sample. That is the whole story in one number.

### 4.2 Posterior

`a_m` is negative for every model and every \(\tau\), with **no posterior mass
at \(a_m>0\)** in 30 000+ effectively independent samples:

| model | \(\tau\) | \(a_m\) (16/50/84) | \(P(a_m>0\mid D)\) | \(\Delta\) posterior |
|---|---|---|---|---|
| M1 | 0.5 | \(-2.37\,[-2.64,-2.10]\) | \(<3\times10^{-5}\) | 0.16 [0.14, 0.19] |
| M1 | 1.0 | \(-3.21\,[-3.60,-2.85]\) | \(<3\times10^{-5}\) | 0.11 [0.09, 0.14] |
| M1 | 2.0 | \(-3.65\,[-4.13,-3.21]\) | \(<3\times10^{-5}\) | 0.10 [0.08, 0.12] |
| M2 | 0.5 | \(-1.70\,[-2.07,-1.33]\) | \(<3\times10^{-5}\) | 0.13 [0.10, 0.15] |
| M2 | 1.0 | \(-2.58\,[-3.12,-2.04]\) | \(<3\times10^{-5}\) | 0.10 [0.07, 0.12] |
| M2 | 2.0 | \(-3.53\,[-4.38,-2.73]\) | \(<3\times10^{-5}\) | 0.09 [0.07, 0.12] |

The model *can* reproduce \(\Delta\approx0.10\). It does so by asserting that, at
fixed \(M_{\rm ecl}\), a cluster with a \(100\,M_\odot\) star is several times
*less* likely to enter the compilation than one with a \(30\,M_\odot\) star.

### 4.3 Bayes factors, and why sign alone is not enough

| model | \(\tau\) | symmetric prior | sign prior | **monotone threshold** |
|---|---|---|---|---|
| M1 | 0.5 | \(1.6\times10^{17}\) | \(4.9\times10^{-2}\) | \(4.9\times10^{-2}\) |
| M1 | 1.0 | \(9.5\times10^{21}\) | \(2.6\times10^{-2}\) | \(2.6\times10^{-2}\) |
| M1 | 2.0 | \(4.2\times10^{23}\) | \(1.2\times10^{-2}\) | \(1.2\times10^{-2}\) |
| M2 | 0.5 | \(1.5\times10^{19}\) | \(2.4\times10^{4}\) | \(1.5\times10^{-3}\) |
| M2 | 1.0 | \(1.4\times10^{22}\) | \(1.4\times10^{11}\) | \(4.2\times10^{-4}\) |
| M2 | 2.0 | \(9.4\times10^{22}\) | \(1.6\times10^{15}\) | \(3.3\times10^{-5}\) |

Three readings, all of which matter:

1. With the symmetric prior the Bayes factor is astronomical and grows with
   \(\tau\). It measures how strongly the data demand *some* monotone dependence
   on \(m_{\max}\) — not support for selection. Quoting it alone would be
   misleading.
2. Restricting to the pre-registered *signs* still leaves a huge Bayes factor
   for M2, because signs alone still admit an inverted slope in the richest
   clusters. **This gap — \(10^{11}\) versus \(4\times10^{-4}\) — is the deficit
   being absorbed by inversion.**
3. Once the selection function must actually be a threshold, the Bayes factor
   is \(\le0.05\): the data prefer **no selection** over physical selection.

### 4.4 Where the deficit actually lives

Partial Spearman correlations of \(u\), controlling for the other covariates:

| covariate | partial \(\rho\) | 95% CI | reading |
|---|---|---|---|
| \(\log M_{\rm ecl}\) | \(-0.48\) | \([-0.61,-0.32]\) | the deficit is a mass effect |
| \(\log t\) | \(-0.16\) | \([-0.34,+0.04]\) | no significant age trend |
| \(\log d\) | \(+0.24\) | \([+0.07,+0.40]\) | **wrong sign** for a flux limit |

A flux-limited threshold predicts \(u\) *falling* with distance; the data do the
opposite. Median \(u\) in high-mass distance tertiles: 0.085, 0.065, 0.156 — no
monotone steepening. Age tertiles: 0.149, 0.077, 0.068 — a mild trend in the
expected direction, but the deficit is already present in the youngest tertile,
where an age-dependent threshold should be weakest.

### 4.5 Cross-catalogue check: real, but not about the high-mass deficit

M&C 2008 (77 clusters, no age, no distance) has median \(u=0.877\)
(\(p=2\times10^{-19}\)). Read as a single number this looks like a sign reversal,
and it was initially reported as one. Binned by mass it is not:

| \(M_{\rm ecl}\) | M&C median \(u\) (n) | W13 median \(u\) (n) |
|---|---|---|
| \(<10\) | 0.964 (37) | — (1) |
| 10–100 | 0.778 (31) | 0.467 (35) |
| 100–1000 | 0.487 (8) | 0.354 (36) |
| \(>10^{3}\) | 0.170 (1) | 0.081 (55) |

The excess is carried entirely by M&C's **low-mass** half, where the two
catalogues do not measure the same quantity: M&C's \(n\) is counted above
\(0.08\,M_\odot\), W13's \(M_{\rm ecl}\) extends to \(0.01\,M_\odot\), and the 24
shared clusters already differ by a factor 0.58 in \(M_{\rm ecl}\). In the only
bin above \(100\,M_\odot\) holding more than a handful of M&C clusters
(100–1000, n=8) the median is 0.487 — no reversal. M&C also contains a **single**
cluster above \(10^{3}\,M_\odot\), so it cannot test the high-mass deficit at all.

Two consequences.

- The check is a **low-mass consistency check**. It shows the catalogue-to-
  catalogue scatter is largest where the test carries no verdict, and it cannot
  arbitrate the high-mass result. It is reported for that reason, not as
  independent support.
- M&C's own documented bias explains its low-mass excess without a mass offset:
  target selection favours regions that contain massive stars, i.e. \(a_m>0\) at
  fixed \(N\) (direction to be confirmed against the full text — the review is
  abstract-level), and §2.2 shows \(a_m>0\) raises \(u\). That is the same sign
  logic as the main result, not a competing explanation of it.

Conversion caveat: `build_dataset.py` sets \(M_{\rm ecl}=n\times0.3601\), the mean
mass over \(0.01\)–\(150\,M_\odot\). For M&C's \(0.08\)–\(150\) counting the
consistent factor is 0.55, which moves the median from 0.877 to 0.825
(\(p=9.5\times10^{-12}\)). The qualitative reading is unchanged, but the factor is
a convention choice inherited from the W13 pipeline and is documented here rather
than left implicit.

### 4.6 Injection–recovery and calibration

The estimator is not unbiased under H0, so the real value must be judged against
simulated catalogues, not against zero.

| test | result |
|---|---|
| 20 catalogues with \(a=0\) | \(a_m\) 5/50/95 = \(-0.71/-0.35/+0.25\); 4/20 positive |
| 5 catalogues with \(a_m=+1.5\) | recovered \(1.41\)–\(1.63\), BF \(8\times10^{15}\)–\(1\times10^{23}\) |
| 3 catalogues with \(a_m=-1.5\) | recovered \(-0.21\) to \(-1.06\), BF 0.3–0.9 |
| **real data** | \(a_m=-3.21\), **0/20** null replicates at or below; \(p<0.05\) |

Three conclusions. The pipeline **has power**: a physical threshold is recovered
with a decisive Bayes factor, so the real-data null is not a failure of the
method. The null distribution is centred at \(-0.35\), so the appropriate
comparison is the simulated distribution — the real value lies far outside it.
And anti-selection is **attenuated** in magnitude (true \(-1.5\) recovered as
\(-0.2\) to \(-1.1\)), consistent with the \(a_0\)–\(a_m\) ridge that appears once
selection saturates; the sign survives, the magnitude does not. The fitted
\(a_m\approx-3\) is therefore a lower bound on how extreme the required
anti-selection is.

### 4.7 The fitted model fails a mass-binned predictive check

Median \(u\) by cluster mass, observed vs posterior predictive (with sampling
noise):

| \(M_{\rm ecl}\) bin | n | observed | M1 predicted | M2 predicted |
|---|---|---|---|---|
| 7–50 | 17 | 0.425 | 0.45 [0.34,0.57] | 0.45 [0.34,0.56] |
| 50–100 | 19 | 0.493 | 0.37 [0.28,0.46] | 0.37 [0.29,0.47] |
| 100–1000 | 36 | 0.354 | 0.24 [0.18,0.29] | 0.25 [0.20,0.32] |
| 1000–10⁴ | 47 | 0.101 | 0.11 [0.08,0.15] | 0.10 [0.07,0.14] |
| 10⁴–3×10⁵ | 8 | 0.048 | 0.24 [0.12,0.39] | 0.15 [0.06,0.32] |

The model fits the bin that carries the verdict but **over-corrects at
\(100\)–\(10^{3}\,M_\odot\)** (observed 0.35, predicted 0.25), i.e. exactly where
the paper claims random sampling works. Absorbing the deficit costs the
low-mass agreement. A correct explanation has to reproduce the whole profile,
not one bin.

### 4.8 Sensitivity to the cluster mass function

The bound in §4.1 is **independent of \(\xi(M)\)** by construction, because
\(\Delta\) conditions on the observed masses. Only the posterior moves, and it
does not:

| \(\xi(M)\) | \(a_m\) | \(P(a_m>0)\) |
|---|---|---|
| \(M^{-2}\) (primary) | \(-2.56\,[-3.12,-2.04]\) | \(<3\times10^{-5}\) |
| flat in \(\log M\) | \(-2.61\,[-3.15,-2.07]\) | \(<3\times10^{-5}\) |
| empirical KDE | \(-2.59\,[-3.15,-2.05]\) | \(<3\times10^{-5}\) |

## 5. What this licenses

**Selection does not explain the deficit.** The statement the paper may make:

> A cluster-inclusion selection function with the signs required by any
> detection or publication argument cannot reproduce the observed median
> deficit: over the prior, such functions never move the median \(u\) below 0.5,
> and their Bayes factor against no selection is \(\le0.05\). The deficit
> instead requires a term of the opposite sign, which is not a selection effect
> but a statement that \(M_{\rm ecl}\) is too large for the observed \(m_{\max}\).

The paper may **not** say selection is "disfavoured but not excluded" in this
bin. The exclusion is quantitative and directional.

### 5.1 What it does not license

Gate 3 removes the selection branch. It does **not** identify the cause, and
three explanations that predict the same sign remain live:

| alternative | source | status after Gate 3 |
|---|---|---|
| IGIMF / optimal sampling | Zinnkann+2026, Yan+2022, Weidner+2010 | untouched — predicts low \(m_{\max}\) at fixed \(M_{\rm ecl}\) directly |
| dynamical ejection / collisions | Banerjee & Kroupa (2012) | untouched — lowers the present-day \(m_{\max}\) (its mass dependence still to verify) |
| \(M_{\rm ecl}\) circularity | Cerviño+2013; task 2 | untouched by construction (caveat 1, below) |

So the correct statement is that the circularity is the only
**selection-adjacent** explanation left, and the one Gate 3 can hand to a next
test — not "the only surviving explanation". The latter is refuted by the closest
comparator in the literature (Zinnkann+2026 argues the physical case from
overlapping data) and by simulations that produce the deficit with no selection
at all (Grudić+2023).

The exclusion is also of the **median**, not the dispersion. Yan+2022 argue that
stochastic mocks overpredict the observed scatter; a selection threshold *reduces*
scatter, so Gate 3 does not exclude selection as a cure for that discrepancy. The
claim must be stated as "cannot produce the median deficit at
\(M_{\rm ecl}>10^{3}\)", and nothing wider.

Gate 3 does not model selection acting through the \(M_{\rm ecl}\) estimate
itself. That is the circularity (task 2). Gate 3's contribution is to make task 2
necessary *and* to give it a sign to test: \(M_{\rm ecl}\) too large for the
observed \(m_{\max}\). Whether the circularity or a physical truncation produces
that sign is exactly what task 2 has to decide.

## 6. Caveats

1. The likelihood conditions on observed \(M_{\rm ecl}\); selection that changes
   the *inferred* mass is outside the model by construction. This is the
   dominant limitation and is the reason the conclusion is "not selection"
   rather than "not anything".
2. \(a_0\) is weakly identified (overall completeness), so coefficient
   *magnitudes* should not be quoted bare; signs, posterior odds and the
   prior-predictive bound are the robust outputs. The posterior is also known to
   be biased low under H0 by \(\approx0.35\) in \(a_m\); the calibration in §4.6
   is what makes the comparison valid.
3. Only W13 is fitted. M&C has no age, no distance and **one** cluster above
   \(10^{3}\,M_\odot\), so it cannot carry the verdict — it is a low-mass
   consistency check only (§4.5), and its apparent reversal is confined to
   \(M_{\rm ecl}<100\).
4. M3 is reported through its prior mass rather than its evidence: 7-D
   quadrature is infeasible and the monotone region is too small
   (\(2.5\times10^{-6}\)) to sample.
5. The exclusion covers the median deficit. It says nothing about
   dispersion-level selection effects, which is the form the objection takes in
   Yan+2022 — a threshold compresses scatter, so that argument is untouched
   (§5.1).

## 7. Reproduce

```bash
.venv/bin/python coding/core/pit_core.py                  # self-test, 12 invariants
.venv/bin/python coding/gate3/gate3_feasibility.py        # prior-predictive bound      (~2 min)
.venv/bin/python coding/gate3/gate3_fit.py                # posterior + evidence        (~14 min)
.venv/bin/python coding/gate3/gate3_evidence_threshold.py # monotone-threshold evidence (~40 s)
.venv/bin/python coding/gate3/gate3_diagnostics.py        # trend tests                 (~10 s)
.venv/bin/python coding/gate3/gate3_ppcheck.py            # mass-binned predictive check
.venv/bin/python coding/gate3/gate3_recovery.py           # calibration + power         (~7 min)
.venv/bin/python coding/gate3/gate3_xi.py                 # xi sensitivity              (~3 min)
.venv/bin/python coding/gate3/fig_selection.py            # figure 4
```

Scripts live under `coding/` by gate (`core/`, `gate2/`, `gate3/`); the layout
and the shared path bootstrap are documented in `coding/README.md`. Running from
the repository root is the intended mode, but the scripts are cwd-independent.

Outputs: `results/gate3/selection_{feasibility,bf,posterior,trends,recovery,ppcheck,xi,evidence_threshold}.csv`,
`results/gate3/selection_{prior_draws,chain,null_am}.npz`,
`figures/fig4_selection.{pdf,png}`.
