# Gate 5 pre-registration — hierarchical Bayesian H0/H1/H2 with age

*Written 2026-11-25, before any fit was run. Any change after this point must be
logged in §9 with a reason.*

## 1. Question

Gates 2–4 are statements about one statistic, \(\Delta=\mathrm{median}(u\mid
M_{\rm ecl}>10^3)\). Gate 5 asks for the likelihood of the individual clusters and
the posterior on the IMF parameters:

> Under H0 (random sampling), H1 (sorted/optimal sampling) and H2
> (\(M_{\rm ecl}\)-dependent \(M_{\rm up}\)), what are the posteriors on
> \((M_{\rm up},\alpha,\sigma_{\rm int})\), which model is preferred, and how much
> intrinsic dispersion must H0 carry to survive?

H3 (selection only) is **not** refitted: Gate 3 bounded it at BF \(\le0.05\) against
the monotone-threshold prior, so it cannot be preferred here. Its evidence is quoted
from `results/gate3/selection_bf.csv`.

## 2. Data and conditioning

* Primary: the 125 Weidner+2013 clusters that carry per-cluster \(m_{\max}\)
  uncertainties (all 125 also carry ages). 3 of them have age \(>5\) Myr.
* Robustness: the 77 Maschberger & Clarke (2008) clusters, with a single shared
  dispersion and \(\sigma_x=1/\sqrt{n_{\rm stars}}\). They have no ages and no
  cluster above \(1029\,M_\odot\); they cannot test the high-mass deficit.
* The fitted object is the **conditional law** \(p(m_{\max}\mid M_{\rm ecl})\).
  The marginal \(p(M_{\rm ecl}\mid\theta)\) is deliberately not used: \(M_{\rm ecl}\)
  is IMF-extrapolated for most clusters (Gate 4), so its distribution is not an
  independent constraint. This matches the published test, which also conditions.
* Measurement model: Gaussian in \(\log_{10}\), with the tabulated asymmetric
  \(m_{\max}\) errors averaged to a symmetric magnitude, and
  \(\sigma_x=\log_{10}(1+\overline{\delta M}/M)\) from the tabulated \(M_{\rm ecl}\)
  errors, floored at 0.02 dex. Age is the upper end of the quoted bracket
  (`age_hi`), the conservative choice used in Gate 3.

## 3. Models

\[
p(y_i^{\rm obs}\mid x_i^{\rm obs},\theta)=\int\!\!\int p(y\mid x,\theta)\,
N\!\left(y;y_i^{\rm obs},\sigma_{y,i}^2+\sigma_{\rm int}^2\right)
N\!\left(x;x_i^{\rm obs},\sigma_{x,i}^2\right)dy\,dx
\]

with \(x=\log_{10}M_{\rm ecl}\), \(y=\log_{10}m_{\max}\).

| model | \(p(y\mid x,\theta)\) | parameters |
|---|---|---|
| **H0** random | MC law from \(N\sim\xi(N)\propto N^{-2}\), \(N\in[10,10^6]\), stars iid from the IMF | \(\alpha, M_{\rm up}, \sigma_{\rm int}\) |
| **H1** sorted | deterministic \(m_{\max}\) solving \(\Phi_>(m_{\max})=1/N(M_{\rm ecl})\) | \(\alpha, M_{\rm up}, \sigma_{\rm int}\) |
| **H2** \(M_{\rm up}\)-dependent | H0 with \(\log_{10}M_{\rm up}(M)=\log_{10}M_{\rm up,0}+\beta(x-3)\) | \(\alpha, M_{\rm up,0}, \beta, \sigma_{\rm int}\) |
| **H0-age** drift | H0 with \(y\to y-\eta\log_{10}(t/1\,{\rm Myr})\) | \(\alpha, M_{\rm up}, \sigma_{\rm int}, \eta\) |

The IMF is the continuity-normalised three-segment Kroupa form with
\((\alpha_1,\alpha_2)=(0.30,1.30)\) fixed and only the high-mass slope \(\alpha\)
free. H2 nests H0 at \(\beta=0\); this is checked numerically to \(10^{-3}\) in
\(\ln L\).

## 4. Priors (frozen)

| parameter | prior | note |
|---|---|---|
| \(\alpha\) | \(N(2.35,0.15^2)\), truncated to \([2.00,2.70]\) | canonical slope and its measured spread; the range is exactly the node grid, so no extrapolation |
| \(\log_{10}M_{\rm up}\) | uniform \([1.30,2.50]\) | \(20\)–\(316\,M_\odot\) |
| \(\sigma_{\rm int}\) | half-normal \((0,0.20^2)\), truncated to \([0,0.60]\) | 0.16 dex is the measured inter-catalogue scatter (Gate 2) |
| \(\beta\) | \(N(0,0.30^2)\), truncated to \([-0.5,1.0]\) | centred on no mass dependence; allows the unphysical direction |
| \(\eta\) | half-normal \((0,0.15^2)\), truncated to \([0,0.60]\) | dex per dex of age; Zhou+2026 fix only the sign |

Sensitivity runs (reported, never substituted for the primary): \(\sigma_{\rm int}\)
prior width 0.10 and 0.30; \(\alpha\) prior width 0.10 and 0.25; fixed global 0.249 dex
mass kernel instead of per-cluster \(\sigma_x\).

## 5. Inference

* Evidence: `dynesty` static nested sampler, 500 live points, `dlogz=0.05`, seed
  20261125. Cross-checks: Laplace at the MAP and importance sampling from a Gaussian
  fitted to the chain (Gate 3's `is_evidence` pattern).
* Posterior: `emcee`, 32 walkers, 3000 steps after 1000 burn-in, initialised at the
  MAP. Convergence: split-\(\hat R<1.05\) for every parameter.
* Second route: WAIC and exact leave-one-cluster-out (125 MAP refits per model).
  BF and LOO are reported side by side; disagreement is a result, not an error.
* Bayes factors are quoted against H0, on the full sample **and** on
  \(M_{\rm ecl}>10^3\) separately. The global BF is dominated by the 70 low-mass
  clusters and does not by itself speak to the paper's claim.

## 6. Decision rules

Let \(\Delta_{\rm pp}\) be the posterior-predictive median \(u\) above
\(10^3M_\odot\), computed under each model's own conditional CDF with the
per-cluster mass-error marginalisation.

| outcome | criterion |
|---|---|
| random sampling survives | \(\mathrm{BF}_{0,1}>3\), \(\mathrm{BF}_{0,2}>3\), and \(\Delta_{\rm pp}(H0)>0.35\) |
| H1 or H2 preferred, deficit persists | \(\mathrm{BF}_{0,m}<1/3\) for \(m=1,2\), and \(\Delta_{\rm pp}<0.30\) for every model |
| a model explains the deficit | that model has \(\Delta_{\rm pp}\ge0.434\) and KS \(p>0.05\) |
| degenerate / identifiability-limited | otherwise: report the map with intervals, no verdict |

0.434 is Gate 4's pre-registered "explains" threshold (\(0.5-1\sigma\)), reused so
that Gate 5 cannot quietly adopt a weaker bar than the gate it follows.

## 7. Predictive and diagnostic checks

* \(\Delta_{\rm pp}\), KS \(p\), observed/predicted median \(m_{\max}\) above \(10^3\),
  and the Gate 3 mass-binned medians, for every model posterior.
* Posterior for \(\sigma_{\rm int}\) plotted against its prior: the value H0 needs in
  order to survive is the headline if it rails.
* Splits: \(M_{\rm ecl}>10^3\) vs below, `low_error` vs not, W13 vs M&C.
* Leave-one-cluster-out influence: shift in \((\alpha,M_{\rm up})\) and in
  \(\Delta_{\rm pp}\); clusters with \(>1\sigma\) pull are named.
* Age: cut at 5 Myr vs drift model vs a \(\log_{10}t\) covariate added to H0.
* Injection–recovery: 12 synthetic catalogues per model at 3 parameter sets, with
  the real \((M,\sigma_x,\sigma_y,t)\) design; bias, 68/95% coverage, and the
  distribution of the BF between the true and the competing models.

## 8. What is out of scope

A joint fit with the Gate 4 estimator (only a labelled variant, §3.7 of the plan);
LEGUS/H\(\alpha\) data; dynamical ejection as a separate hypothesis; clusters without
per-cluster \(m_{\max}\) errors beyond the M&C robustness fit; any claim that the IMF
slope is measured (the \(\alpha\)–\(M_{\rm up}\) degeneracy is the map's content).

## 9. Amendments

*(append here; never rewrite an earlier entry)*

**2026-11-25 — analysis amendments A1–A6 (details in `doc/plans/gate5-plan.md` §11).**
None of the frozen priors in §4 or the decision rules in §6 changed. The
amendments are numerical and bookkeeping only:

* A1 the node grid was refined (9 \(\alpha\) nodes, 0.05 dex in \(\log M_{\rm up}\))
  after V3 showed the planned grid had \(\sim1\) log unit of interpolation error
  within 10 log units of the maximum.
* A2 V1's target is restated on the 125-cluster subsample (0.0857 rather than the
  127-cluster 0.0792).
* A3 the age cut keeps 120 clusters (five, not three, have age \(>5\) Myr).
* A4 the \(\log M_{\rm up}\) node grid was extended to 0.70 so H2's implied
  per-cluster \(M_{\rm up}\) is not floored at 1.30 for 20–40 % of clusters.
  The *prior* on the base \(\log M_{\rm up}\) is still \(U[1.30,2.50]\).
* A5 a post-hoc, labelled \(M_{\rm ecl}=100\,M_\odot\) split was added because 29 %
  of the sample has \(M_{\rm ecl}<100\,M_\odot\), where the conditional law is an
  extrapolation. It is diagnostic only and cannot select the preferred model.
* A6 a \(\theta\)-independent \(\Delta\log m\) factor was removed from the
  likelihood; it cancels within a model but would have corrupted every Bayes
  factor against H1. All reported numbers are post-fix.

**2026-11-25 — M&C dispersion.** For the M&C robustness fit only, the single shared
dispersion is given a \(U[0.05,0.80]\) prior, because there it represents the total
scatter rather than an extra term on top of per-cluster errors. This is a labelled
deviation and does not affect the W13 fits.

**2026-11-26 — diagnostic corrections and scope of the completed run.** The
frozen W13 priors and decision thresholds above still apply.

- The PIT for each fitted model uses its observed-mass CDF, including the same
  measurement and intrinsic scatter as the likelihood. The canonical reference
  PIT retains the original convention for validation and is compared on the
  same age-cut clusters for the prior check. WAIC uses the log of the mean
  likelihood at each cluster; the older mean-log calculation was corrected
  from saved draws. Neither correction changes the W13 posterior or evidence.
- M&C uses its stated shared-scatter prior in the fitter. The earlier M&C pass
  used the W13 prior because it was installed on the wrong model instance. The
  corrected fit has a distinct cache key. Its 1029-solar-mass maximum leaves
  one cluster above the deficit threshold.
- The delivered recovery tests use 12 replicates each at three H0 truths and
  one H2 truth. MAP fits report bias and between-replicate scatter. Simulations
  swap in synthetic observations and inject 0.10 dex intrinsic scatter in
  addition to measurement error. Earlier summaries used a stale observation
  binding or omitted the injected scatter. Laplace evidence and the fraction
  within one across-replicate standard deviation are not reported as Bayes-factor
  calibration or credible-interval coverage.
- Reported splits are catalogue and mass (including the labelled 100-solar-mass
  split). Pointwise MAP LOO scores are reported for H0/H1/H2; the planned
  `low_error` split, individual parameter-influence table, global-bandwidth
  evidence refit, and posterior coverage simulation were not run. The two
  prior-width checks use posterior reweighting, and the 0.249-dex bandwidth is
  checked at the canonical IMF. Figure 6 focuses on the IMF degeneracy, the H2
  slope, the deficit statistic, and pooled PIT; scatter is tabulated.
