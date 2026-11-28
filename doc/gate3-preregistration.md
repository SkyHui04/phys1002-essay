# Gate 3 pre-registration — cluster-inclusion selection

*Written 2026-11-18, before any selection fit was run. Any change after this
point must be logged in §9 with a reason.*

## 1. Question

Can a **plausible** cluster-inclusion selection function absorb the observed
high-mass deficit \(m_{\max}^{\rm obs}/m_{\max}^{\rm pred} = 0.46\)
(median \(u=0.079\)) at \(M_{\rm ecl}>10^{3}\,M_\odot\), leaving H0 (random
sampling) viable? If not, the deficit stands with selection ruled out as an
explanation.

## 2. A result that constrains the whole exercise

Conditioning on \(M_{\rm ecl}\) is what the test does. Therefore a selection
function that depends on the **covariates only**,

\[
P_{\rm sel} = P_{\rm sel}(M_{\rm ecl}, t, d),
\]

cannot change the conditional law of \(m_{\max}\mid M_{\rm ecl}\): it is a
function of the conditioning variables and cancels between numerator and
normalisation. Consequence, stated before fitting:

> Selection of the form "we studied nearby / young / massive clusters" produces
> \(\Delta \equiv {\rm median}(u\mid M_{\rm ecl}>10^{3}) = 0.5\) exactly, for any
> coefficient values.

A deficit at fixed \(M_{\rm ecl}\) therefore requires selection that depends on
\(m_{\max}\) **given** \(M_{\rm ecl}\) — i.e. the decision to publish a cluster
is entangled with the mass of its most massive star. That is either (i) a
detection threshold on \(m_{\max}\), or (ii) the circularity: \(M_{\rm ecl}\) is
extrapolated from the observed stellar population, so a low \(m_{\max}\) lowers
the inferred mass.

Gate 3 tests (i). It cannot test (ii) — that is task 2, and §7 forbids
attributing a positive Gate 3 result to (ii).

## 3. Data

127 Weidner+2013 clusters, `keep=True`. Covariates:
\(x_m=\log_{10}m_{\max}\), \(x_M=\log_{10}M_{\rm ecl}\), \(x_t=\log_{10}t\)
(Myr, `age_hi`), \(x_d=\log_{10}d\) (kpc; 4 rows NaN).

M&C 2008 is excluded from the fit (no \(t\), no \(d\), no \(M_{\rm ecl}>10^{3}\)).
It is used only to check the *sign* of \(u\)-residuals.

## 4. Models

Parent density \(p_{\rm pop}(M,m\mid\theta)=p_0(m\mid M;\theta)\,\xi(M)\), with
\(p_0\) from the W13 random-sampling cloud (500k clusters, Gaussian kernel,
bw = 0.249 dex) and \(\xi(M)\propto M^{-2}\) as the primary cluster mass
function (W13's \(\xi(N)\propto N^{-2}\) with \(M\propto N\)).
Systematic alternatives for \(\xi\): empirical KDE of the 127 masses; flat in
\(\log M\). Reported as a systematic, not tuned away.

Selection, logistic in **a priori fixed** standardised covariates,

\[
P_{\rm sel}=\sigma\!\big(a_0+a_m z_m+a_M z_M+a_t z_t+a_d z_d
+a_{mM}z_mz_M+a_{mt}z_mz_t+a_{md}z_mz_d\big),
\qquad
z_q=\frac{x_q-\mu_q}{s_q},
\]

with \(\mu,s\) fixed **before** seeing the data:

| \(q\) | \(\mu_q\) | \(s_q\) |
|---|---|---|
| \(m\) | 1.5 (30 \(M_\odot\)) | 0.5 dex |
| \(M\) | 2.5 (316 \(M_\odot\)) | 1.0 dex |
| \(t\) | 1.0 (10 Myr) | 0.5 dex |
| \(d\) | 0.0 (1 kpc) | 0.5 dex |

Likelihood, with \(t_i,d_i\) treated as fixed covariates (so no model of their
population distribution is needed):

\[
\ln\mathcal{L}=\sum_i\Big[\ln P_{\rm sel}(z_i)+\ln p_0(m_i\mid M_i;\theta)
-\ln Z_i\Big],\qquad
Z_i=\iint P_{\rm sel}\,p_0\,\xi\,{\rm d}\log M\,{\rm d}\log m .
\]

Model ladder:

| model | free coefficients | meaning |
|---|---|---|
| **M0** | none | H0, random sampling |
| **M1** | \(a_0,a_m\) | pure \(m_{\max}\) detection threshold |
| **M2** | \(a_0,a_m,a_M,a_{mM}\) | threshold whose strength varies with cluster mass |
| **M3** | M2 + \(a_t,a_d,a_{mt},a_{md}\) | threshold varies with age and distance |

Priors: \(a_k\sim N(0,\tau^2)\) iid, \(\tau\in\{0.5,1,2\}\); \(a_0\sim N(0,2^2)\)
throughout. \(\tau\) is the identifiability axis, not a fitted quantity.

## 5. Primary statistic

\[
\Delta = {\rm median}\big(u \mid M_{\rm ecl}>10^{3}\,M_\odot\big),\qquad n=55 .
\]

Observed: \(\Delta_{\rm obs}=0.079\). Under M0, \(\Delta\sim\) median of 55
uniforms (mean 0.5, sd 0.066).

Reported for each model and each \(\tau\):
1. **Prior predictive** distribution of \(\Delta\) (no data used);
2. **Posterior predictive** distribution of \(\Delta\);
3. Bayes factor vs M0 by Savage–Dickey at \(a=0\) (M0 is nested), cross-checked
   by grid quadrature for M1.

## 6. Falsification criteria (fixed now)

- **Selection explains it** if the 95% prior-predictive interval of \(\Delta\)
  contains 0.079 *and* BF(M2 or M3 : M0) \(\ge 3\) with coefficient signs
  matching §7.
- **Selection cannot explain it** if BF \(\le 1/3\), *or* if explaining it needs
  \(|a_k|>3\) (i.e. >99.7% prior tail) *or* signs contradicting §7 in the
  coefficient that carries the effect.
- Otherwise **degenerate**: publish the identifiability map, no verdict. This is
  a permitted outcome and must be stated as such in the abstract.

## 7. Physical sign expectations

| coefficient | expected | reason |
|---|---|---|
| \(a_m\) | \(>0\) | a brighter/more massive star is easier to classify |
| \(a_{mM}\) | \(<0\) | threshold matters less in rich clusters (they always have an O star) |
| \(a_{mt},a_{md}\) | \(<0\) | at fixed \(m_{\max}\), older/farther clusters are harder |

Note the direction: \(a_m>0\) truncates the **low**-\(m_{\max}\) tail, which pushes
\(\Delta\) **up**, not down. To push \(\Delta\) down one needs either
\(a_m<0\) (low \(m_{\max}\) preferentially *published* — implausible) or a
positive \(a_{mM}\) with a specific magnitude. This asymmetry is the physical
core of Gate 3 and is stated before fitting.

## 8. Additional pre-registered diagnostics

- Partial Spearman correlations of \(u\) with \(x_M,x_t,x_d\) and with
  \(\log m_{\max}\), each controlling for the other three, with bootstrap CIs.
  Prediction if selection drives the deficit: \(u\) must trend with the
  selection covariates.
- Bin the 55 high-mass clusters by distance tertile and by age; the deficit must
  steepen with distance and age.
- Injection–recovery: simulate catalogues with known \(a\) under M1/M2, recover
  \(a\) and BF. Pass = unbiased \(a\) within 1 posterior sd and BF sign correct.
- All random seeds fixed; sampler settings recorded in output.

## 9. Amendments

*Each entry records what changed, why, and at which point in the run it was
decided. No amendment changes a fitted number; 9.1 and 9.3 change how a
pre-registered criterion is **read**, 9.2 changes what a coefficient is compared
against.*

### 9.1 The decision rule is evaluated on monotone thresholds, not on signs (amends §6)

**Changed.** A prior draw or posterior sample counts as "selection explains the
deficit" only if it reaches \(\Delta\le0.081\) **and** the selection probability
is non-decreasing in \(m_{\max}\) at every one of the 55 high-mass clusters.
§6's "coefficient signs matching §7" is retained as a necessary condition but is
no longer sufficient.

**Why.** The §6 criterion tests the sign of \(a_m\), not the sign of the slope
over the region that matters. A logistic with \(a_m>0\) on average can still fall
with \(m_{\max}\) at fixed \(M_{\rm ecl}\) through \(a_{mM}\), and the
feasibility run showed this is not a corner case: of all prior draws that reach
\(\Delta\le0.081\), **100%** have a negative slope margin at some observed
cluster (`frac_explaining_with_inverted_slope = 1.0`, all models, all \(\tau\)).
A function that assigns lower selection probability to the more massive star is
not a detection threshold; calling it one would let the objection "selection did
it" be answered by a construction no observer would defend.

**When.** Written after the prior-predictive feasibility run (step 3), before
any posterior or Bayes factor was computed (step 4). The number that forced it
is the 1.0 above.

**Effect.** Strictly harder to satisfy than §6. It is the reason the headline
comparison is sign-prior versus threshold, not symmetric prior versus M0.

### 9.2 Coefficients are judged against the simulated null, not against zero (amends §6, third bullet)

**Changed.** §6's cut "explaining it needs \(|a_k|>3\)" is applied to the
**calibrated** statistic: the fitted \(a_m\) is compared with the distribution
obtained by refitting catalogues generated under \(a=0\), not with 0.

**Why.** The estimator is biased under the null. Twenty simulated H0 catalogues
give \(a_m\) 5/50/95 = \(-0.71/-0.35/+0.25\) (4/20 positive). Reading
\(|a_m|>3\) against zero would therefore credit the fit with \(\approx0.35\) of
signal it does not have, and the bias is in the direction that inflates the
result. The same mechanism attenuates genuine anti-selection: a true
\(a_m=-1.5\) is recovered as \(-0.21\) to \(-1.06\). Magnitudes are therefore
quoted as lower bounds on how extreme the required selection is, and the sign is
the robust output.

**When.** Written after the injection–recovery run (step 6), i.e. after the fit
of step 4. It does not alter the fit; it fixes the comparison the pre-registered
threshold is applied to. This ordering is stated here rather than smoothed over.

**Effect.** The verdict does not depend on it: the real \(a_m\) lies outside the
simulated null (0/20 replicates at or below, null minimum \(-1.27\)), and the
threshold Bayes factor is already \(<1\) without any calibration.

### 9.3 M3 enters through its monotone-threshold prior mass, not through a Bayes factor (amends §6, first bullet)

**Changed.** §6 allows the verdict to be carried by BF(M2 **or** M3 : M0). M3's
contribution is instead reported as the prior mass of the region that is
simultaneously a monotone threshold and able to reach the observed \(\Delta\):
\(2.5\times10^{-6}\).

**Why.** The monotone-threshold region of the 7-D M3 prior is too small to
sample (no draws in \(4\times10^{5}\)), so neither the threshold-restricted
evidence nor a posterior inside that region can be estimated; 7-D quadrature was
not run. Reporting a sign-only BF for M3 would fall foul of 9.1, since that
prior mass reaches the deficit only by inversion.

**Effect.** M3 cannot rescue the "selection explains it" branch, because the
branch is a disjunction and M2 (which nests M1) already returns
\(\mathrm{BF}\le0.05\). The claim made in the memo is correspondingly narrow: age
and distance dependence **do not open a threshold route**, not "M3 is
disfavoured by a factor X".

### 9.4 Additional diagnostics added after the fit (not part of the decision)

Two checks were added once the numbers existed: a mass-binned posterior
predictive check, and a re-fit under three choices of \(\xi(M)\). Both are
reported in full, including the one that goes against the model (the
\(100\)–\(10^{3}\,M_\odot\) bin is over-corrected). Neither is used to reach the
verdict, which rests only on §5–§7 as amended above. The \(\xi(M)\) check
confirms what §4 already implies: \(\Delta\) conditions on \(M_{\rm ecl}\), so
the feasibility bound is independent of \(\xi(M)\) by construction, and only the
posterior could have moved.
