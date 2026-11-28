# Gate 5 — Hierarchical Bayesian H0/H1/H2 with age (working plan)

*Task: remaining-task 3 of `contexts/0-condensed-context.md` §4.*
*Started 2026-11-25. This file is the live plan; update §10 after every step.*

---

## 1. Question and scope

Gate 2 rejected random sampling with a PIT/KS test; Gate 3 removed cluster-inclusion
selection; Gate 4 removed the \(M_{\rm ecl}\) circularity as a sufficient cause. All
three are *frequentist statements about one statistic* (\(\Delta = \mathrm{median}\,u\)
above \(10^3\,M_\odot\)). None of them estimates the IMF parameters, and none of them
compares generative models on the likelihood of the individual clusters.

Gate 5 asks the question the paper actually needs:

> Given per-cluster \((M_{{\rm ecl},i}, m_{\max,i})\) with their errors, what are the
> posteriors on \((M_{\rm up}, \alpha, \sigma_{\rm int})\) under H0 (random),
> H1 (sorted/optimal) and H2 (\(M_{\rm ecl}\)-dependent \(M_{\rm up}\)), and which
> model — if any — is preferred once age is modelled rather than assumed away?

Deliverable is an **identifiability map**, not a verdict. A Bayes factor near 1 is a
result and must be reported as one.

Scope decisions taken with the author (2026-11-25):

| decision | choice |
|---|---|
| primary sample | W13, 125 clusters with per-cluster \(m_{\max}\) errors (all have ages) |
| M&C | robustness fit only: 77 clusters, no per-cluster errors, no ages, one cluster just above \(10^3\) |
| H3 (selection only) | **not refitted**: Gate 3 already fixed it at "absent" (BF \(\le 0.05\)); quoted by reference |
| age | primary = cut at \(\le 5\) Myr (120 clusters); secondary = explicit drift model H0-age |
| evidence | `dynesty` nested sampling (installed 2026-11-25); Laplace + importance sampling as a cross-check; WAIC + exact LOO refits as a second route |
| splits | mass (\(>10^3\) vs below), `low_error` flag, catalogue; **no LEGUS split** (no LEGUS data in the repo) |
| conditioning | \(p(m_{\max}\mid M_{\rm ecl})\), i.e. the same conditional law the published test uses; the marginal \(p(M_{\rm ecl}\mid\theta)\) is deliberately not used because \(M_{\rm ecl}\) is IMF-extrapolated (Gate 4) |
| runtime | main run \(<60\) min of compute |

Explicitly out of scope: a joint fit with the Gate 4 estimator (added only as a
labelled robustness variant, §3.7), LEGUS/H\(\alpha\) data, dynamical-ejection
models as a separate hypothesis.

---

## 2. The models

Notation: \(x=\log_{10}M_{\rm ecl}\), \(y=\log_{10}m_{\max}\), \(\sigma_{x,i}\),
\(\sigma_{y,i}\) the tabulated errors, \(\sigma_{\rm int}\) an intrinsic dispersion
in \(y\) at fixed \(x\). All models share the same measurement model:

\[
p(y_i^{\rm obs}\mid x_i^{\rm obs},\theta)=\int\!\!\int
p(y\mid x,\theta)\,N(y;y_i^{\rm obs},\sigma_{y,i}^2+\sigma_{\rm int}^2)\,
N(x;x_i^{\rm obs},\sigma_{x,i}^2)\;dy\,dx .
\]

**H0 — random sampling, universal IMF.** \(p(y\mid x)\) is the conditional law of the
largest star in a cluster of mass \(M_{\rm ecl}\), with \(N\sim\xi(N)\propto N^{-2}\),
\(N\in[10,10^6]\), stars iid from a continuity-normalised 3-segment IMF with
\((\alpha_1,\alpha_2)=(0.3,1.30)\) fixed and \((\alpha_3,M_{\rm up})\) free.
Parameters: \((\alpha, M_{\rm up}, \sigma_{\rm int})\).

**H1 — sorted/optimal sampling.** \(m_{\max}\) is deterministic given \(M_{\rm ecl}\):
the mass at which the expected number of stars above it is one,
\(\Phi_{>}(m_{\max})=1/N(M_{\rm ecl})\). Parameters: \((\alpha, M_{\rm up},
\sigma_{\rm int})\); \(\sigma_{\rm int}\) is the scatter *around* the sorted relation.
No Monte Carlo needed.

**H2 — random sampling with \(M_{\rm ecl}\)-dependent \(M_{\rm up}\).**
\(\log_{10}M_{\rm up}(M)=\log_{10}M_{\rm up,0}+\beta\,(x-3)\).
\(\beta=0\) nests H0. Parameters: \((\alpha, M_{\rm up,0}, \beta, \sigma_{\rm int})\).
\(\beta<0\) is allowed and is the direction the data would need; it is unphysical for
IGIMF/optimal sampling and the posterior sign is itself a result.

**H0-age — age drift.** Same as H0, with a systematic shift
\(\delta_i=-\eta\log_{10}(t_i/1\,{\rm Myr})\) applied to \(y\) (dex per dex), i.e.
older clusters are predicted to have *lower* \(m_{\max}\). Parameters:
\((\alpha, M_{\rm up}, \sigma_{\rm int}, \eta)\), \(\eta\ge 0\).

**H3.** Gate 3's model. Its evidence is already computed
(`results/gate3/selection_bf.csv`); it is quoted, not recomputed. H3 is H0 plus a
selection term that Gate 3 bounded at BF \(\le0.05\) against the monotone-threshold
prior, so it cannot win here.

---

## 3. Design

### 3.1 Parametrised IMF (`imf_param.py`)

`ParamIMF(alpha2, m_up)` reproduces `core/imf.py::kroupa2002` exactly at
\((2.35,150)\) — verified: \(\langle m\rangle\) identical to 1e-15, `cdf` max error 0,
`ppf` round-trip clean. It exposes `cdf`, `ppf`, `survival`, `sorted_mmax`,
`mean`. Sampling 5e5 clusters takes 5 s and reproduces the cached
`rs_cloud_kroupa2002.npz` **bit-identically** (same seed and algorithm), so the
engine is a true extension of the accepted baseline.

### 3.2 Likelihood engine (`engine.py`)

A **node grid** in \((\alpha,\log M_{\rm up})\):

* \(\alpha\): 9 nodes, \(2.00\)–\(2.70\) step \(0.0875\)
* \(\log_{10}M_{\rm up}\): 38 nodes, \(0.70\)–\(2.50\) step \(0.05\), plus the
  canonical \(\log_{10}150\) so V1 can be exact
* 342 nodes, \(5\times10^5\) clusters each, common random numbers (same seed, same
  \(N\) draws, same uniforms) so the log-likelihood is smooth in \(\theta\)

The \(\log M_{\rm up}\) floor is **0.70 (5 \(M_\odot\))**, not the prior's 1.30:
H2 evaluates the density at the *implied* per-cluster
\(\log M_{\rm up,0}+\beta(x_i-3)\), which reaches \(\sim1.0\) for the lowest-mass
clusters. A grid must cover the values the model implies; with the floor at 1.30,
20–40 % of clusters sat on a boundary and H2's evidence was an unquantified lower
bound (amendment A4).

For each node and each cluster, store the **conditional density**
\(D_{ij}=p(\log m\mid x_i^{\rm obs},\theta_{\rm node})\) on a 160-point \(\log m\)
grid over \([-1.10,2.60]\), after marginalising the joint density over the
\(M_{\rm ecl}\) error with the cluster's own \(\sigma_{x,i}\) (240-bin \(\log M\)
grid over \([0.20,6.20]\)). Rows hold *probability mass per bin* and are normalised,
so \(\sum_j D_{ij}=1\) and no bin-width factor is applied later.

Evaluation at arbitrary \(\theta\):

1. arithmetic bilinear interpolation over the four surrounding nodes, renormalise
   each row, hard-truncate \(D_{ij}=0\) for \(m>M_{\rm up}(x_i)\).
   (Arithmetic beats geometric here: V3 is 0.0–0.4 in \(\ln L\) versus 0.1–1.3.)
2. \(p_i=\sum_j D_{ij}(\theta)\,N(y_i;y_j,\sigma_{y,i}^2+\sigma_{\rm int}^2)\).
   The kernel is a normalised *density*, so \(\sum_j D_{ij}K_j\) is already the
   predictive density: multiplying by \(\Delta\log m\) would add a
   \(\theta\)-independent constant that is harmless within a model but corrupts every
   Bayes factor against H1 (amendment A6).
3. \(\ln L=\sum_i\ln p_i\).

Cost \(\approx1\) ms per evaluation, so nested sampling and MCMC are cheap.

### 3.3 Validation gates (must pass before any fit)

| id | check | result |
|---|---|---|
| V1 | engine at \((2.35,150,\sigma_{\rm int}=0)\), fixed 0.249 dex global kernel, reproduces the published PIT on the same 125 clusters | median \(u=0.2353\) vs 0.2351; \(\Delta=0.0853\) vs 0.0857; max \(\lvert\Delta u\rvert=0.0064\); corr \(=0.999987\); KS \(p=6.8\times10^{-11}\) |
| V2 | interpolation at a node returns that node's density | max error \(1.3\times10^{-14}\) |
| V3 | off-node interpolation vs directly generated clouds, at points within 10 log units of the maximum, \(\sigma_{\rm int}=0.10\) | \(\lvert\Delta\ln L\rvert=0.23,0.23,0.45\) (cloud-to-cloud noise alone is 0.6–1.2) |
| V4 | `sorted_mmax` vs brute-force inversion of \(\Phi_>\) at the observed masses | max relative error \(<10^{-3}\) |
| V5 | H2 nests H0 at \(\beta=0\); H0-age nests H0 at \(\eta=0\) | \(<10^{-6}\) in \(\ln L\) |
| V6 | per-cluster bandwidth variant | \(\Delta=0.0853\) (vs 0.0857 global), reported as a labelled model choice |

V1 is the regression anchor: the engine is only trusted if it lands on the published
number. The published \(\Delta=0.0792\) is the 127-cluster value; on the 125 clusters
with errors it is 0.0857, which is the number compared here.

The one large V3 deviation is at \((2.20,2.10)\), 48 log units below the maximum: it
carries weight \(e^{-48}\) in the evidence and cannot affect any reported quantity.
It is recorded in `validation.csv` as a labelled diagnostic rather than hidden.

### 3.4 Priors (frozen before the first fit)

| parameter | prior | justification |
|---|---|---|
| \(\alpha\) | \(N(2.35,0.15^2)\) truncated \([2.0,2.7]\) | canonical slope and its measured spread; the degeneracy Weidner+2014 concede is exactly "how far can \(\alpha\) move" |
| \(\log_{10}M_{\rm up}\) | uniform \([1.30,2.50]\) | 20–316 \(M_\odot\); covers 150 and the lower values the deficit would need |
| \(\sigma_{\rm int}\) | half-normal \((0,0.20^2)\) truncated \([0,0.6]\) | measured inter-catalogue scatter is 0.16 dex (Gate 2); sensitivity to 0.10 and 0.30 |
| \(\beta\) | \(N(0,0.30^2)\) truncated \([-0.5,1.0]\) | centred on "no mass dependence"; allows the unphysical direction |
| \(\eta\) | half-normal \((0,0.15^2)\) truncated \([0,0.6]\) | dex per dex of age; Zhou+2026 sign only |

Sensitivity runs (all reported, none substituted for the primary): \(\sigma_{\rm int}\)
prior width 0.10 / 0.30; \(\alpha\) prior width 0.10 / 0.25; fixed global 0.249 dex
mass kernel instead of per-cluster errors.

### 3.5 Inference and comparison

* **Evidence**: `dynesty` static nested sampler, 500 live points, `dlogz=0.05`,
  fixed seed. Cross-checks: Laplace approximation at the MAP and importance
  sampling from a Gaussian fitted to the chain (the Gate 3 pattern, reusable).
* **Posterior**: `emcee`, 32 walkers, 3000 steps, 1000 burn-in, initialised at the
  MAP. Chains stored thinned in `results/gate5/chains_*.npz`.
* **Second route**: WAIC and exact leave-one-cluster-out (125 MAP refits per model,
  Nelder–Mead). LOO is the check that the BF is not a prior-width artefact; the two
  can disagree and that disagreement is reportable.
* **Bayes factors**: against H0, on the full sample and on \(M_{\rm ecl}>10^3\)
  separately. The global BF is dominated by the 70 low-mass clusters; the high-mass
  BF is the one that speaks to the paper's claim. Both are reported, always labelled.

### 3.6 Predictive checks (the bridge to Gates 2–4)

For each model's posterior: draw 200 parameter sets, compute the implied
\(u_i=F(m_{\max,i}\mid M_{{\rm ecl},i})\) under that model, and report

* \(\Delta=\mathrm{median}(u\mid M_{\rm ecl}>10^3)\) with a 68% interval,
* KS \(p\) of \(u\) against uniformity,
* observed/predicted median \(m_{\max}\) in the \(>10^3\) bin,
* the mass-binned medians used in Gate 3's predictive check.

These are directly comparable to the published 0.079 and to Gate 4's corrected
0.171, which is what makes the paper's argument continuous across gates.

### 3.7 Splits, influence, robustness

* **Mass split**: fit on \(M_{\rm ecl}\le10^3\) and \(>10^3\) separately (the second
  has 54 clusters with errors; the posteriors will be wide and that is the point).
* **Small-\(N\) validity split** (labelled, post-hoc): \(M_{\rm ecl}\le/>10^2\).
  29 % of the sample has \(M_{\rm ecl}<100\,M_\odot\), i.e. \(N\sim10\)–\(100\)
  stars, where "the cluster upper mass limit" is being stretched. The split asks
  whether an H2 preference is carried by those objects or survives where the
  conditional law is meaningful. It is post-hoc and is reported as such.
* **`low_error` split**: 61 flagged clusters.
* **Catalogue**: M&C robustness fit with a single shared \(\sigma_y\) and
  \(\sigma_x=1/\sqrt{n_{\rm stars}}\); no age term (no ages). It cannot test the
  deficit (max \(M_{\rm ecl}=1029\)) and the memo must say so.
* **Leave-one-cluster-out**: 125 MAP refits per model; report the shift in
  \((\alpha,M_{\rm up})\) and in \(\Delta\), flag any cluster with \(>1\sigma\) pull.
* **Circularity variant** (labelled): replace \(M_{\rm ecl}\) by the Gate 4
  estimator-branch values where available and refit H0/H1. Reuses
  `results/gate4/estimator_validation.csv`; not part of the primary comparison.

### 3.8 Age

Primary: \(t\le5\) Myr (drops 5 of the 125: two at 6 Myr, one each at 7, 8 and 9 Myr;
the two clusters at exactly 5.0 Myr are kept, leaving 120). Secondary: H0-age drift, fitted on all
125 with the \(\eta\) prior above. Reported: \(\eta\) posterior, BF(H0-age/H0),
and whether the age cut changes \((\alpha,M_{\rm up})\) beyond the posterior width.
Also a model-independent check: add \(\log_{10}t\) as a covariate to the H0
likelihood and report its coefficient (the likelihood analogue of Gate 3's partial
correlation, which found age n.s.).

### 3.9 Injection–recovery (remaining-task 4, the part Gate 3 did not cover)

12 synthetic catalogues per model at 3 representative parameter sets, with the real
\((M,\sigma_x,\sigma_y,t)\) design. Refit with MAP + Laplace. Report bias, 68/95%
coverage, and the distribution of BF(true model vs the other two). Also run the
H0-truth null: \(\Delta\) must be centred on 0.5.

---

## 4. Decision rules (frozen before the fits)

Let \(\Delta_{\rm pp}\) be the posterior-predictive median \(u\) above \(10^3M_\odot\)
and BF\(_{ij}\) the Bayes factor of \(i\) against \(j\).

| outcome | criterion |
|---|---|
| **random sampling survives** | BF\(_{0,1}>3\) and BF\(_{0,2}>3\) and \(\Delta_{\rm pp}(H0)>0.35\) |
| **H1 or H2 preferred, deficit persists** | BF\(_{0,m}<1/3\) for \(m\in\{1,2\}\), and \(\Delta_{\rm pp}<0.30\) for every model |
| **a model explains the deficit** | that model has \(\Delta_{\rm pp}\ge0.434\) (Gate 4's threshold) and KS \(p>0.05\) |
| **degenerate / identifiability-limited** | anything else: publish the map with intervals, no verdict |

The third row is the only one that would overturn Gates 2–4, and it requires the
model to clear the same 0.434 bar that Gate 4 pre-registered.

---

## 5. Deliverables

```
doc/plans/gate5-plan.md               this file (live)
doc/gate5-preregistration.md          priors + decision rules + §9 amendments
coding/gate5/imf_param.py             parametric IMF, validated against core/imf.py
coding/gate5/engine.py                node grid, conditional densities, interpolation
coding/gate5/models.py                H0/H1/H2/H0-age likelihoods + priors
coding/gate5/gate5_validate.py        V1-V4 -> results/gate5/validation.csv
coding/gate5/gate5_fit.py             dynesty + emcee + Laplace/IS -> evidence, posterior
coding/gate5/gate5_predictive.py      posterior predictive Delta, KS, binned checks
coding/gate5/gate5_splits.py          mass/low_error/catalogue splits, LOO, circularity variant
coding/gate5/gate5_age.py             age cut vs drift, covariate check
coding/gate5/gate5_recovery.py        injection-recovery + BF calibration
coding/gate5/fig_bayes.py             figures/fig6_bayes.{pdf,png}
results/gate5/*.csv, *.npz            every number in the memo
results/cache/bayes_nodes_*.npz       node densities (regenerable, ~4 min)
contexts/3-gate5-hierarchical.md      memo: numbers + what they license
README updates                        coding/, results/, condensed-context §4 item 3
```

`results/regression_anchor/` is **not** touched.

---

## 6. Step sequence, acceptance criteria, runtime

| # | step | acceptance | est. |
|---|---|---|---|
| 1 | scaffolding: `coding/gate5/`, imports, `imf_param.py` | reproduces `kroupa2002` exactly; `sorted_mmax` matches brute force | 30 min |
| 2 | **write `doc/gate5-preregistration.md`** | priors + decision rules frozen before any fit | 25 min |
| 3 | `engine.py` + node cache | V1 passes to the stated tolerance | 45 min (4 min compute) |
| 4 | `gate5_validate.py` V2–V4 | all pass, `validation.csv` written | 20 min |
| 5 | `models.py` H0/H1/H2/H0-age | likelihood finite on the prior, nests H0\(\subset\)H2 at \(\beta=0\) to \(10^{-3}\) | 40 min |
| 6 | `gate5_fit.py` dynesty + emcee + cross-checks | V6; BF(H0/H0)=1; all chains converge (\(R<1.05\)) | 90 min (6 min compute) |
| 7 | `gate5_predictive.py` | \(\Delta_{\rm pp}\) brackets 0.079 for H0 at the prior-predictive; H0 synthetic gives 0.5 | 40 min |
| 8 | `gate5_splits.py` | mass/flag/catalogue splits + LOO written | 60 min |
| 9 | `gate5_age.py` | age cut vs drift; \(\eta\) posterior; covariate coefficient | 30 min |
| 10 | `gate5_recovery.py` | bias/coverage table; BF calibration | 60 min (15 min compute) |
| 11 | `fig_bayes.py` | fig 6, 4 panels, readable at 1-column width | 45 min |
| 12 | memo `contexts/3-gate5-hierarchical.md` | every number traceable to a CSV; claim limits stated | 45 min |
| 13 | READMEs + condensed-context update + full rerun | clean rerun; run order documented | 25 min |

Total \(\approx6\) h of work, \(<60\) min of compute.

---

## 7. Risks and fallbacks

| risk | mitigation |
|---|---|
| node interpolation distorts the likelihood | V2/V3; if V3 fails, increase the node grid rather than accept the error |
| BF dominated by the width difference (Lindley) rather than fit | report BF, WAIC, LOO and \(\Delta_{\rm pp}\) side by side; the decision rule needs \(\Delta_{\rm pp}\), not BF alone |
| \(\sigma_{\rm int}\) rails against the prior bound (H0 can only absorb the deficit by broadening) | that *is* the result; report the posterior against the prior and the \(\sigma_{\rm int}\) value needed, with the sensitivity priors |
| H2's \(\beta\) rails negative | report it as "the data require an unphysical direction"; add H2s (saturating) as a labelled diagnostic if time allows |
| high-mass subset too small for stable evidence (54 clusters) | report intervals, not point BFs; LOO per cluster; no verdict from that subset alone |
| dynesty multimodal / under-sampled | 500 live points, `dlogz=0.05`, repeat with a different seed and require agreement |
| M&C fit is uninformative | it is a low-mass consistency check only; labelled as such in the memo |

---

## 8. What this can and cannot license

**Can**: posteriors on \((\alpha,M_{\rm up},\sigma_{\rm int})\) for three sampling
models; Bayes factors with a pre-registered prior; a quantified statement of how much
intrinsic dispersion H0 needs to survive; the age-drift amplitude; recovery-calibrated
uncertainties; an identifiability map showing where the models are distinguishable.

**Cannot**: a claim that the IMF slope is 2.6 (the \(m_{\max}\) data alone cannot
separate \(\alpha\) from \(M_{\rm up}\) — that degeneracy is the map's content); a
LEGUS/H\(\alpha\) comparison; a dynamical-ejection test; a statement about clusters
without per-cluster \(m_{\max}\) errors (M&C); a resolution of the circularity beyond
the labelled variant in §3.7.

---

## 9. Feasibility already checked (2026-11-25, before step 1)

* `dynesty 3.2.0` installs into `.venv` and imports.
* `ParamIMF(2.35,150)` reproduces `core/imf.py::kroupa2002`: \(\langle m\rangle\)
  identical, `cdf` max error 0.
* 5e5-cluster cloud from `ParamIMF` is **bit-identical** to
  `results/cache/rs_cloud_kroupa2002.npz` (same seed/algorithm).
* Binned conditional density + per-cluster kernels reproduces the published PIT:
  median \(u=0.2353\) vs 0.2351, \(\Delta=0.0853\) vs 0.0792 (the small offset is
  the finite bin width), per-cluster \(u\) correlation 0.99999, max \(|du|=0.006\).
* Likelihood evaluation cost \(\approx1\) ms; 35 nodes take \(\approx4\) min.
* Data facts confirmed: 125 W13 clusters have \(m_{\max}\) errors and ages; 5 of
  those have age \(>5\) Myr (two at 6 Myr, one each at 7, 8, 9 Myr), so the cut
  leaves 120; M&C has no errors, no ages, and no cluster above
  \(1029\,M_\odot\).

## 10. Progress log

| step | status | note |
|---|---|---|
| 0 | done | context read; code read (`imf`, `pit_core`, `selection`, `gate3_fit`); clarification round answered; feasibility prototypes in `temp/` |
| 1 | done | `coding/gate5/imf_param.py`; self-test 8/8, incl. bit-identical cloud and sorted relation vs brute force |
| 2 | done | `doc/gate5-preregistration.md` frozen before any fit (priors, decision rules, scope) |
| 3 | done | `engine.py`; V1 reproduces the PIT (max\|du\| 0.0064, corr 0.999987); α grid refined to 9 nodes |
| 4 | done | V2–V6 pass; `results/gate5/validation.csv`; final node cache 9×38 |
| 5 | done | `models.py` H0/H1/H2/H0-age; self-test passes; H2 nests H0 at \(\beta=0\) and H0-age nests H0 at \(\eta=0\) to \(<10^{-6}\) |
| 6 | done | primary fit, 120 clusters: \(\ln Z\) H0 \(-15.23\pm0.09\), H1 \(-12.07\pm0.08\), H2 \(-3.40\pm0.11\), H0-age \(-14.59\pm0.09\); BF vs H0 \(1/23/1.4\times10^5/1.9\); IS agrees to 0.26, Laplace fails on H0/H2 (A6) |
| 7 | done | Observed-mass PIT medians: H0 0.408, H1 0.419, H2 0.389, H0-age 0.403. Prior check: simulated median 0.140 [0.004, 0.865], age-matched observed 0.0959 at the 41st percentile. |
| 8 | done | H2/H0 = 2094 below \(10^3\), 1.19 above it, and 0.453 in M&C with its shared-scatter prior. LOO-MAP: H2 improves on H0 by 9.11 ± 3.38 paired log units. Combined splits and pointwise scores saved. |
| 9 | done | Cut vs full changes H0 means by at most 0.34 pooled posterior SD; full-sample \(\eta=0.124\) with central-interval half-width 0.071; high-mass PIT-age Spearman \(\rho=-0.378\), \(p=0.0068\). |
| 10 | done | 96 MAP refits with synthetic observations and 0.10 dex injected scatter. Matched H0 absolute mean bias ≤0.023 in slope and ≤0.028 dex in the log upper limit; matched H2 biases +0.022 and +0.064 dex. Reports MAP bias and sampling scatter. |
| 11 | done | `figures/fig6_bayes.pdf`: (a) \(\alpha\)-\(M_{\rm up}\) ridge, (b) \(\beta\) posterior vs prior, (c) \(\Delta_{\rm pp}\) vs the 0.434 bar, (d) PIT curves |
| 12 | done | `contexts/3-gate5-hierarchical.md` reports corrected model comparison, absolute fit, age, mass/catalogue splits and recovery, with claim limits. |
| 13 | done | READMEs and condensed context updated, preregistration deviations logged, and final outputs regenerated from verified fit caches where applicable. V1–V6 rerun; pointwise WAIC/LOO and recovery row counts cross-checked. No cold-cache end-to-end rerun. |

## 11. Amendments

*(append here; never rewrite an earlier entry)*

**A1 (2026-11-25) — node grid refined after V3.** The planned \(5\times7\) grid with
0.175 dex \(\alpha\) spacing left \(\sim2\) log units of interpolation error in the
rejection region and \(\sim1\) within 10 log units of the maximum. \(\alpha\) was
refined to 9 nodes (0.0875 dex), \(\log M_{\rm up}\) to 0.05 dex plus an exact
\(\log 150\) node, and interpolation changed from geometric to arithmetic
(density arithmetic 0.0–0.4 \(\ln L\) vs geometric 0.1–1.3 at the tested points).
V3 now tests points chosen by posterior relevance rather than by coordinate.

**A2 (2026-11-25) — V1 target restated on the 125-cluster subset.** The published
\(\Delta=0.0792\) is the 127-cluster value; the same statistic on the 125 clusters
that have \(m_{\max}\) errors is 0.0857. V1 compares against 0.0857 and also reports
the 127-cluster value for continuity. Nothing about the acceptance changes.

**A3 (2026-11-25) — age cut keeps 120, not 122.** Five of the 125 clusters have
age \(>5\) Myr (two at 6 Myr, one each at 7, 8, 9); the two at exactly 5.0 are kept.
All counts and cache tags use 120.

**A4 (2026-11-25) — \(\log M_{\rm up}\) grid extended to 0.70.** The first H2 fit put
20 % (median \(\theta\)) to 41 % (worst posterior sample) of clusters on the
\(\log M_{\rm up}=1.30\) grid floor, because the implied per-cluster
\(\log M_{\rm up,0}+\beta(x_i-3)\) reaches \(\sim1.0\) for the lowest-mass clusters.
A boundary that binds is a numerical artefact, not a model: the grid was extended to
0.70 (5 \(M_\odot\)) and H2 is refitted. The running fraction still clipped is
recorded as `clip_frac` in `evidence.csv`. The *prior* is unchanged — the grid is
not the prior.

**A5 (2026-11-25) — added a labelled \(M_{\rm ecl}=100\,M_\odot\) split.** 29 % of the
sample has \(M_{\rm ecl}<100\,M_\odot\) (\(N\sim10\)–\(100\) stars), where the
conditional model is an extrapolation. The split is post-hoc, motivated by that
validity concern, and cannot be used to select a preferred model; it is there to show
whether an H2 preference is carried by the smallest clusters.

**A6 (2026-11-25) — fixed a normalisation bug in \(\ln L\).** The stored density is
probability mass per bin and the kernel is a density, so the extra \(\Delta\log m\)
factor was a \(\theta\)-independent constant. Within a model it cancels; between H0/H2
and H1 it does not, and would have shifted every Bayes factor by \(n\log\Delta\log m\).
All numbers reported here are post-fix; the pre-fix run is not used.

**A7 (2026-11-26) — H1's PIT includes \(\sigma_{\rm int}\).** `h1_cdf` returned
\(P(m_{\rm sorted}<m_{\rm obs})\), a step function, because the deterministic relation
has no scatter. Its PIT was therefore 0/1 per cluster and its \(\Delta_{\rm pp}\)
(0.159) was not comparable to the other models. The CDF is now convolved with the
same \(\sigma_{\rm int}\) the likelihood uses, which moves H1's \(\Delta_{\rm pp}\) to
0.42. This changes no evidence, only the diagnostic.

**A8 (2026-11-26) — double-log bug in the synthetic generators.** `sample_mmax`
returns \(\log_{10}m_{\max}\); both the prior-predictive check and the recovery
simulation applied `log10` again, producing negative "masses" and a degenerate
prior-predictive \(\Delta=0\). The check caught it precisely because a prior-predictive
that returns exactly 0 is impossible. Fixed at all three call sites; recovery was
rerun. The validation gates use `cdf` directly and were never affected.

**A9 (2026-11-26) — subset fits use a labelled cheaper sampler.** 400 live points,
`dlogz=0.10`, 24 walkers \(\times\) 2000 steps, cached with `_fast`. The primary
sample keeps 500 live / `dlogz=0.05` / 32\(\times\)3000. Subset Bayes factors are
quoted to \(\pm0.1\) in \(\ln Z\), which is coarser than the primary but adequate
for a diagnostic split.

**A10 (2026-11-26) — \(\Delta_{\rm pp}\) is undefined on low-mass-only subsets.**
The `lo3` and `lo2` fits contain no cluster above \(10^3\), so
\(\Delta_{\rm pp}\) is written as `nan`. M&C has one such cluster, at 1029;
its PIT is not an ensemble test of the deficit.

**A11 (2026-11-26) — recovery checkpoints after every replicate.** The first run
lost 23 minutes of fits to a `KeyError` in the summary loop; `recovery.csv` is now
rewritten after each replicate.

**A12 (2026-11-26) — recovery binds synthetic observations and injects scatter.**
The tabulated conditional densities depend on cluster mass and its error;
the likelihood must evaluate them at the synthetic stellar masses. Fixed that
binding and sampled from the Gaussian mixture used by the fitter with injected
scatter 0.10 dex. The MAP-only summary reports bias and sampling scatter;
Laplace estimates were unstable and do not calibrate the nested Bayes factors.

**A13 (2026-11-26) — regenerate PIT, WAIC and M&C.** Fitted PITs use the
observed-mass CDF; the published validation statistic keeps the original
convention. WAIC uses the correct pointwise log-mean likelihood and can be
recomputed from saved draws. M&C installs its shared-scatter prior on the
model actually passed to the sampler. These fixes preserve W13 evidence and
LOO scores. The condensed memo uses only the corrected diagnostics.
