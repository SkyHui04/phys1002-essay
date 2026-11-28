# Gate 5 — Hierarchical Bayes on the sampling law

## 1. What Gate 5 had to decide

Which model best describes the conditional distribution of the most massive star,
and does that model account for the high-mass deficit seen in Gates 2–4?
The primary analysis uses 120 Weidner et al. (2013; W13) clusters with measured
\(m_{\max}\) uncertainties and ages \(\le5\) Myr. The age-drift check uses all 125
eligible W13 clusters. The age cut and drift use W13's tabulated upper age
when a range is given. Gate 3 already tested H3 (selection-only, BF \(\le0.05\)),
so it was not refitted. There is no LEGUS comparison; the catalogue check uses
Maschberger & Clarke (2008; M&C), with different error and age information.

The likelihood predicts observed \(\log_{10}m_{\max}\) conditional on tabulated
\(\log_{10}M_{\rm ecl}\) and its uncertainty. It does not use a likelihood for the
cluster-mass distribution or model the census estimator explicitly. Gate 4's
estimator-consistent result remains a separate check. All models convolve their
intrinsic relation with the quoted errors and an additional scatter
\(\sigma_{\rm int}\) in dex. H0 uses random sampling with a universal upper IMF
limit; H1 uses the deterministic expected-one-above relation plus scatter;
H2 uses random sampling with \(\log M_{\rm up}(M)=\log M_{\rm up,0}+\beta
(\log M_{\rm ecl}-3)\); H0-age shifts H0 by \(-\eta\log_{10}(t/{\rm Myr})\) dex.

## 2. Results

### Posterior and evidence

Entries are medians [16th, 84th percentiles]; H2's upper limit is quoted at
\(M_{\rm ecl}=10^3\,M_\odot\). `posterior.csv` also gives means and standard deviations.

| Model | \(\alpha\) | \(M_{\rm up}/M_\odot\) | \(\sigma_{\rm int}\) (dex) | Extra parameter | \(\ln Z\) | BF vs H0 |
|---|---:|---:|---:|---|---:|---:|
| H0 | 2.489 [2.439, 2.538] | 87 [76, 101] | 0.046 [0.015, 0.087] | — | −15.23 ± 0.09 | 1 |
| H1 | 2.360 [2.297, 2.414] | 65 [55, 78] | 0.167 [0.141, 0.193] | — | −12.07 ± 0.08 | 23.4 |
| H2 | 2.247 [2.155, 2.330] | 38 [34, 42] | 0.098 [0.065, 0.129] | \(\beta=0.295\) [0.259, 0.327] | −3.40 ± 0.11 | \(1.36\times10^5\) |
| H0-age | 2.460 [2.410, 2.514] | 96 [83, 113] | 0.047 [0.015, 0.089] | \(\eta=0.107\) [0.044, 0.182] | −14.59 ± 0.09 | 1.88 |

Dynesty gives H2 the highest evidence. Gaussian importance sampling agrees to
within 0.26 in \(\ln Z\); the MAP Laplace estimate is 7.24 log units lower for H2
and is unsuitable for calibrating model selection in recovery. Split,
rank-normalized walker \(\hat R\) is below 1.027 for all W13 primary parameters;
walkers in the same ensemble are dependent, so this is a mixing diagnostic.
Figure 6 shows the positive \(\alpha\)–\(M_{\rm up}\) covariance and how the
inferred location changes by model.

WAIC (lower is better) is 25.56, 20.69, −1.10, and 24.85 for H0, H1, H2,
and H0-age, respectively. Reweighting the posterior under each preregistered
alternative width for the \(\alpha\) or \(\sigma_{\rm int}\) prior leaves
H2/H0 between \(1.07\times 10^5\) and \(1.58\times 10^5\).

In leave-one-cluster-out MAP refits, H0/H1/H2 score −12.31, −11.26, and −3.20
log units. Paired differences vs H0 are +1.05 ± 5.00 for H1 and +9.11 ± 3.38
for H2. These are point-estimate predictive comparisons, using 120 refits per
model, rather than posterior-integrated LOO. `loo_points.npz` gives the
held-out log density of each cluster in the primary sample order.

### Fit at high mass

| Model | High-mass median PIT, \(\Delta_{\rm pp}\) [16th, 84th] | Pooled KS \(p\), median |
|---|---:|---:|
| H0 | 0.408 [0.362, 0.448] | 0.052 |
| H1 | 0.419 [0.365, 0.482] | 0.350 |
| H2 | 0.389 [0.348, 0.441] | 0.589 |
| H0-age | 0.403 [0.364, 0.449] | 0.058 |

The statistic is the median PIT of the 50 W13 clusters above
\(10^3\,M_\odot\), summarized across posterior draws. The frozen criterion
requires a median of at least 0.434 and a pooled KS \(p>0.05\). **No model
meets that criterion.** H1 comes closest on the high-mass median, while H2
has the best pooled PIT and evidence. All four central intervals include
0.434, so the shortfall is not precisely measured. The literal decision
table gives the identifiability-limited outcome: none of its first three rows
passes, including the row that requires *every* model to have
\(\Delta_{\rm pp}<0.30\). The posterior-draw KS values are descriptive; the same
data were used to fit the models.

A separate check generated 300 catalogues varying \(\alpha\) and \(M_{\rm up}\)
under their H0 priors and evaluated them against the fixed canonical IMF with
the original 0.249-dex cluster-mass kernel. The median \(\Delta\) was 0.140
(5th–95th percentiles 0.004–0.865); the observed 0.0959 on the same age-cut
sample was at the 41st percentile. That is a check on sensitivity to IMF
parameters. The percentage of simulations rejected by a KS comparison to the
fixed canonical IMF is not a false-positive rate for a composite H0 test.

### Mass and catalogue splits

| W13 subset, age \(\le 5\) Myr | \(n\) | BF H1/H0 | BF H2/H0 |
|---|---:|---:|---:|
| \(M_{\rm ecl}>10^3\,M_\odot\) | 50 | 0.035 | 1.19 |
| \(M_{\rm ecl}\le10^3\,M_\odot\) | 70 | 168 | 2094 |
| \(M_{\rm ecl}>100\,M_\odot\) | 86 | 26.2 | 203 |
| \(M_{\rm ecl}\le100\,M_\odot\) | 34 | 36.6 | 7.42 |

H2's advantage is concentrated below \(10^3\,M_\odot\), and survives removing
the 34 lightest clusters. Above \(10^3\,M_\odot\), H2 and H0 have similar
evidence, while H1 is disfavoured. The two subsets have separate parameter
fits; their Bayes factors do not multiply to give the pooled Bayes factor.

**M&C (77 clusters):** H2/H0 is 0.453 (\(\Delta\ln Z=-0.792\)); WAIC is
79.48 for H2 and 80.01 for H0. The catalogue does not reproduce the strong W13
preference. This check compares only H0 and H2, sets the individual
\(\sigma_y\) to 0.02 dex, and estimates a shared scatter with a uniform
0.05–0.80 dex prior.

### Age and injection–recovery

Adding the five older clusters changes the H0 posterior means by at most
0.34 pooled posterior standard deviations. On all 125, H0-age has BF 2.49
relative to H0 and \(\eta=0.124\) with a 16th–84th percentile half-width of
0.071 dex per dex. This is modest evidence for the specified drift. The residual
PIT under H0 decreases with age: above \(10^3\,M_\odot\),
Spearman \(\rho=-0.378\) (nominal \(p=0.0068\)) on the cut sample. The
correlation is descriptive and is not an age-adjusted comparison among all
sampling laws. The full-sample age variant does not meet the deficit criterion
(\(\Delta_{\rm pp}=0.392\)).

**Injection–recovery:** 48 synthetic W13 catalogues, 12 per truth setting,
were each refitted with H0 and H2 (96 MAP fits). In the three H0 truth settings,
the matched H0 fit's absolute mean bias is at most 0.023 in \(\alpha\) and
0.028 dex in \(\log_{10} M_{\rm up}\). For the H2 truth setting, the matched H2
biases are +0.022 and +0.064 dex, with across-replicate standard deviations of
0.104 and 0.153 dex, respectively. Injected \(\beta=0.27\) recovers a mean
0.219 (SD 0.095). Fitting H0 to that same H2 truth biases \(\alpha\) upward by
0.159 and the pivot log upper mass by 0.283 dex, illustrating sensitivity to
the assumed model. This checks recovery within the fitted family and design;
it does not calibrate the Bayes factors or posterior coverage.

## 3. What the results license

The data constrain an IMF slope and upper limit **conditional on the sampling
model**. H2 has the strongest evidence on the full age-cut catalogue, but the
high-mass subset offers little leverage to separate H0 from H2. The positive
\(\beta\) is a phenomenological description of the catalogue; it does not
identify a physical IGIMF mechanism, and H1 is only one implementation of a
deterministic relation. The analysis does not measure a universal stellar
upper-mass limit. Gates 3 and 4 retain their independent conclusions about
selection and the inferred mass estimator.

## 4. Caveats

- Validation V1 at the fixed canonical IMF reproduces the reference PIT on the
  125-cluster sample (correlation 0.999987, \(\Delta=0.0853\) vs 0.0857). The
  model comparison uses fitted parameters and different error treatment. V2–V6
  pass their stated checks; interpolation verification is local to the tested
  points. The extended H2 grid reaches below the prior floor on the pivot mass;
  a low implied cluster-specific limit is allowed, and some draws hit the grid
  boundaries. The \(\le100\,M_\odot\) subset is particularly sensitive to the
  conditional model's low-mass extrapolation.
- The cloud models use a mass-error kernel over their simulated cluster
  population. H1 integrates its deterministic relation over a Gaussian mass
  error directly. The resulting evidence compares these specific conditional
  likelihoods, including how each handles the latent cluster mass.
- The age comparison models a single log-age drift in H0. It does not test
  arbitrary stellar evolution, age-dependent selection, or interactions
  between age and sampling law. The age prior is one-sided.
- The catalogue comparison is between separately fitted samples; they are not
  treated as independent measurements of one joint dataset. M&C lacks ages
  and individual mass errors and has at most one cluster above the deficit
  threshold, so its high-mass PIT is not an ensemble test of the deficit.
- Scope differences from the initial preregistration are recorded in its
  amendments. In particular, MAP injection–recovery does not measure posterior
  interval coverage or the false-selection rate of nested Bayes factors.

## 5. Reproduce

Follow the Gate 5 commands in `results/README.md`. `engine.py` builds the node
cache on demand. The primary models share the seed and the 9×38 node grid;
subsets use the labelled faster sampler. The preregistration and progress log
are `doc/gate5-preregistration.md` and `doc/plans/gate5-plan.md`.

| Path | Contents |
|---|---|
| `results/gate5/validation.csv` | V1–V6 |
| `results/gate5/evidence.csv`, `posterior.csv`, `chains_age5.npz` | Model comparison and posterior draws |
| `results/gate5/pointwise_age5.npz` | Draw-by-cluster log likelihoods used in primary WAIC |
| `results/gate5/prior_sensitivity.csv` | Reweighting for the alternate scatter and slope prior widths |
| `results/gate5/predictive.csv`, `prior_predictive.csv`, `pit_age5.npz` | PIT diagnostics |
| `results/gate5/splits.csv`, `splits_*.csv`, `loo.csv`, `loo_points.npz` | Subset evidence and held-out predictions |
| `results/gate5/age.csv` | Age-cut sensitivity, drift and residual age correlations |
| `results/gate5/recovery.csv`, `recovery_summary.csv` | Synthetic replicates and parameter recovery |
| `figures/fig6_bayes.pdf`, `figures/fig6_bayes.png` | Figure 6 |
