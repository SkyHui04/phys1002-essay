# Annotated bibliography: maximum stellar mass versus cluster mass

This bibliography covers the project's priority reading list and additional sources that bear directly on its claims. Locators refer to the linked full text unless stated otherwise. The companion [claim audit](literature-claim-audit.md) separates conclusions drawn by those authors from this project's results.

## Closest comparison and extragalactic evidence

### Zinnkann et al. (2026) — `Zinnkann2026`

*The \(m_{\max}\)–\(M_{\rm ecl}\) relation in the LEGUS clusters.* A&A **709**, A4. [DOI](https://doi.org/10.1051/0004-6361/202556969) · [ADS](https://ui.adsabs.harvard.edu/abs/2026A%26A...709A...4Z/abstract) · [Full text, accepted arXiv v1](https://arxiv.org/pdf/2603.24697v1).

**Summary.** Models young extragalactic clusters (initial stellar masses \(10^{2.5}\)–\(10^5\,M_\odot\), ages 1–4 Myr), with stellar evolution, Hα synthesis, dynamical ejections, age uncertainty and field-star contamination. The random algorithm samples to a target cluster mass then removes the last draw (§2.2.1); the deterministic population is generated with optimal sampling (§2.2.2). The field-star sensitivity test adds up to 10% of the original cluster **mass**, not 10% of its star count (§2.7, field-star contamination discussion).

**Useful findings.** The observational comparison uses Jung et al.'s integrated \(L_{\mathrm{H}\alpha}/M_{\rm cl}\) versus \(M_{\rm cl}\); the model's \(m_{\max}\) diagrams are a separate diagnostic (§3.3, §§4.2–4.3, Fig. 7). The initial model set has 160 clusters per scheme; the final comparison pools two treatments with and without added field stars and down-samples the sparsely observed high-mass end (§§3.3, 4.1–4.2, Table D.6). The binned test uses mass edges \(10^{2.5},10^3,10^{3.5},10^4\,M_\odot\) and reports nominal \(p\sim10^{-4}\) (optimal) and \(p\sim10^{-25}\) (random), with reduced \(\chi^2\) about 4 and 17 respectively (§4.3). The authors describe optimal sampling as consistent within their modelling framework (§5); the numerical test licenses **better relative agreement**, not a good absolute fit by conventional thresholds. There is no Galactic W13 fit, Bayesian comparison, or fitted publication-selection function. The publisher PDF was inaccessible here; these locators and numbers are from the accepted proofs on arXiv.

### Jung et al. (2023) — `Jung2023`

*Universal Upper End of the Stellar Initial Mass Function in the Young and Compact LEGUS Clusters.* ApJ **954**, 136. [Full text](https://arxiv.org/pdf/2307.15831).

**Summary.** Uses 375 young clusters and compact associations in five galaxies, with SED-derived ages \(\le4\) Myr and masses \(>500\,M_\odot\) (§2.1, Tables 1–2). The input catalogue did not require Hα emission; Hα non-detections enter as upper limits (§§2.2–3, Fig. 4).

**Useful findings.** The combined binned mass trend in \(L_{\mathrm{H}\alpha}/M_{\rm cl}\) is consistent with a universal upper IMF in the range studied; the authors discuss an apparent trend in NGC 7793, upper-limit treatment and photon leakage (§§3–4, Figs. 4 and 6, Table 3). The data are integrated light and SED masses. The study does not supply an independently measured \(m_{\max}\) per cluster. Zinnkann reuses these data with different forward models and a two-dimensional distributional comparison. The papers are alternative interpretations of substantially the same observations.

### Andrews et al. (2013) — `Andrews2013`

*An Initial Mass Function Study of the Dwarf Starburst Galaxy NGC 4214.* ApJ **767**, 51. [DOI](https://doi.org/10.1088/0004-637X/767/1/51) · [Full text](https://arxiv.org/pdf/1302.5006).

**Summary.** Uses HST photometry of 52 young unresolved clusters in NGC 4214. Compares the mass-normalized ionizing output with population-synthesis predictions, including stochastic SLUG models (§§3–5, Table 1, Figs. 5–7).

**Useful findings.** The observed ratio is consistent with the authors' universal upper-IMF models down to bins with mean mass around \(700\,M_\odot\). Their comparison disfavors the particular mass-dependent stochastic truncation they test, including a \(30\,M_\odot\) ceiling in the \(10^3\,M_\odot\) model. It is an integrated-light constraint; it does not adjudicate every deterministic sampling model. See Weidner et al. (2014) for a direct critique.

### Weidner, Kroupa & Pflamm-Altenburg (2014) — `Weidner2014`

*Sampling methods for stellar masses and the \(m_{\max}\)–\(M_{\rm ecl}\) relation in the starburst dwarf galaxy NGC 4214.* MNRAS **441**, 3348. [DOI](https://doi.org/10.1093/mnras/stu640) · [Full text](https://arxiv.org/pdf/1404.1075v2).

**Summary.** Distinguishes sampling algorithms and re-examines the Andrews et al. NGC 4214 interpretation (§§2.1, 3–4, Fig. 3).

**Useful findings.** The abstract's “high degree of degeneracy” refers to the ambiguity between predictions and interpretations in this comparison. The paper demonstrates why an upper cutoff imposed on random draws is different from forcing the largest draw to lie on a specified curve (§§2.1, 3, 4). This motivates comparing H1 with H2 separately; the paper does not establish a likelihood ridge or a Bayes factor for W13.

## Galactic data, tests and mass inference

### Weidner, Kroupa & Pflamm-Altenburg (2013) — `Weidner2013` / W13

*The \(m_{\max}\)–\(M_{\rm ecl}\) relation, the IMF and IGIMF: probabilistically sampled functions?* MNRAS **434**, 84. [DOI](https://doi.org/10.1093/mnras/stt1002) · [Full text](https://arxiv.org/pdf/1306.1229v2).

**Summary.** Literature compilation of young regions, predominantly Galactic but including Local Group objects such as R136. Where a stellar census above a threshold or in a mass window is supplied, the authors extrapolate a canonical IMF over \(0.01\)–\(150\,M_\odot\); elsewhere they retain published masses. Mass errors use census uncertainty when supplied and assumptions about binaries and membership; many \(m_{\max}\) values come from spectral-type calibrations, with literature values for some objects (§2, Appendix A, Tables A1–A2 in the accepted preprint; the data table is Table 4 in journal numbering). The source describes its intended selection as younger than 4 Myr, preferably younger than 3 Myr, with no known supernova remnants. The present project's \(\le5\) Myr cut is a separate analysis decision.

**Useful findings.** W13's two-sample KS test uses shortest geometric distances in log–log space to the random-sampling mean relation, rather than a cluster-by-cluster conditional percentile. It rejects at the 0.001 level in both the full and lower-error test samples (137 and 74; §2.2, Figs. 2–3). Its conclusion's “76%” is the **fraction of clusters with errors whose error bounds are consistent with the fitted polynomial**, not a fraction of variance explained (§4; §2.2 gives 77%). W13 §2.1 also reports the older mass-bin symmetry evidence from Weidner et al. (2010), including a significant intermediate bin. W13 §2 and Appendix A document the estimator and error construction used to motivate Gate 4.

### Maschberger & Clarke (2008) — `MaschbergerClarke2008`

*Maximum stellar mass versus cluster membership number revisited.* MNRAS **391**, 711. [DOI](https://doi.org/10.1111/j.1365-2966.2008.13903.x) · [Full text](https://arxiv.org/pdf/0808.4089v2).

**Summary.** Combines cluster-first and massive-star-first samples and compares the maximum mass with membership \(n\). The massive-star-first targets populate the upper conditional tail; the combined catalogue is incomplete and biased (§§3–4, Fig. 2, Appendix B).

**Useful findings.** Appendix A gives the maximum order statistic. Section 4 explicitly calculates conditional cumulative probabilities and tests their uniformity with KS. The naive combined sample deviates strongly in the direction of **too many high percentiles**; in their illustrative fixed-percentile completeness wedge the KS probability is about 0.20 (Figs. 2–3). The conclusion is provisional, mainly about the lack of compelling suppression in small-\(n\) clusters (§5). This is a direct precedent for both the probability-integral-transform test and a selection treatment; it is not a fitted inclusion probability for W13. The project reuses part of the same observational literature, so this is not an independent high-mass replication.

### Weidner, Kroupa & Bonnell (2010) — `Weidner2010`

*The relation between the most-massive star and its parental star cluster mass.* MNRAS **401**, 275. [DOI](https://doi.org/10.1111/j.1365-2966.2009.15633.x) · [Full text](https://arxiv.org/pdf/0909.1555).

**Summary.** Compares a young-cluster compilation with Monte Carlo centiles for random sampling and explores census completeness, mass definitions, stellar mass calibrations and feedback (§§2–3).

**Useful findings.** The signed-rank comparison to the simulated median gives \(1.9\times10^{-7}\) for \(100<M_{\rm ecl}/M_\odot\le10^3\) and \(2.8\times10^{-9}\) above \(10^3\,M_\odot\) for the updated calibration; the older calibration gives 0.035 and \(1.2\times10^{-8}\), respectively (§3.2, Figs. 6–7). The reported plateau near \(25\,M_\odot\) over roughly \(10^3\)–\(4\times10^3\,M_\odot\) is a result for that sample (§4). Use it as prior directional evidence, especially at high mass. Do not recast the historical literature as rejecting only above \(10^3\,M_\odot\).

### Cerviño et al. (2013a) — `Cervino2013a`

*Crucial aspects of the initial mass function I: The statistical correlation between the total mass of an ensemble of stars and its most massive star.* A&A **553**, A31. [DOI](https://doi.org/10.1051/0004-6361/201219504) · [Full text](https://arxiv.org/pdf/1303.7237).

**Summary.** Derives the order statistic at fixed membership and shows how the assumed membership distribution matters when inferring membership or total stellar mass from partial information (§3, Figs. 3–4). With a normalized IMF, the one-expected-exceedance equation defines a characteristic mass: at fixed \(N\), the maximum is below it with probability \((1-1/N)^N\), approaching 0.37. The equation does not give the observed maximum. Likewise \(N\langle m\rangle\) is the expected, rather than realized, sum (§5, eqs. 28–29).

**Useful findings.** Critiques both the IMF-derived masses and the conditional test in Weidner et al. (2010), arguing for a joint \((m_{\max},N)\) comparison if \(N\) is inferred (§5, points 6–8). Distinguish the validity of a conditional test given its observational model from treating an inferred covariate as an exact independent input. Gate 4 addresses published versus simulated mass estimation under the chosen baseline; it does not implement every aspect of the joint analysis Cerviño proposes.

### Cerviño et al. (2013b) — `Cervino2013b`

*Crucial aspects of the initial mass function II: The inference of total quantities from partial information on a cluster.* A&A **553**, A32. [DOI](https://doi.org/10.1051/0004-6361/201220937) · [Full text](https://arxiv.org/pdf/1303.7238).

**Summary.** Derives probability distributions for total membership and stellar mass from a partial census, as functions of its completeness limit, detected count and membership prior. Examples compare probabilistic inference with conventional algebraic extrapolations (§§4–6).

**Useful findings.** This is a direct precedent for probabilistic treatment of IMF-based cluster-mass inference, and shows why limited census data and the choice of prior matter. It does not report what fraction of W13's high-mass percentile deficit changes when W13's estimator is applied to its null simulations. Cite it alongside Paper I when describing Gate 4's motivation and narrower empirical contribution.

### Yan, Jerabkova & Kroupa (2023) — `Yan2023`

*The most massive stars in very young star clusters with a limited mass: Evidence favours significant self-regulation in the star formation processes.* A&A **670**, A151. [DOI](https://doi.org/10.1051/0004-6361/202244919) · [Full text](https://arxiv.org/pdf/2211.13244). Preprint dated 2022; cite the publication as 2023.

**Summary.** Compares a curated compilation, partly based on W13, with stochastic simulations incorporating adopted mass errors. The test uses counts outside predicted centiles and other diagnostics; the conclusion gives about \(4.5\sigma\) with adjustable IMF, conditional on an unbiased sample and uncertainties not being overestimated, and about \(7\sigma\) for the canonical \(150\,M_\odot\) case (§§2–5, Figs. 2–4, §9).

**Useful findings.** The paper explicitly proposes mechanisms that may remove one or both tails, tighten the apparent relation, or couple the measured maximum and IMF-extrapolated total (§§7.1–7.2). It attempts to reduce estimator dependence by excluding systems with few detected stars, and explores error assumptions (§§7.4–7.5); it does not propagate the W13 census estimator on matched simulated catalogues. Its evidence for tightness addresses a different statistic from the high-mass signed median deficit. Section 8.1 separately distinguishes deterministic sampling from randomly sampling a truncated IMF.

### Weidner & Kroupa (2006) — `WeidnerKroupa2006`

*The maximum stellar mass, star-cluster formation and composite stellar populations.* MNRAS **365**, 1333. [Publisher full text](https://academic.oup.com/mnras/article/365/4/1333/993404).

**Summary and use.** Early compilation and Monte Carlo comparison of fixed-membership random, mass-constrained and stochastic sorted sampling (§2.2). Sorted sampling is favored under their main assumptions; the discussion of a steeper high-mass slope explicitly qualifies this ranking. Cite as a sampling comparison precedent. Its sorted-drawing algorithm is not identical to deterministic optimal sampling or to random draws under a mass-dependent cutoff.

### Clarke & Maschberger (2010) — `ClarkeMaschberger2010`

*Cluster mass dependent truncation of the upper IMF: evidence from observations and simulations.* [Full text](https://arxiv.org/pdf/1009.0100).

**Summary and use.** Their review notes little compelling evidence for extra suppression at lower memberships but an apparent deficit at the largest memberships, subject to target selection and age errors (§§2, 4–5). They recommend using more than the maximum to test for truncation in rich clusters. Useful prior recognition of the mass-dependent diagnostic and of alternative explanations; it is not an error-aware W13 reanalysis.

## Selection, age and dynamical alternatives

### Hunt et al. (2026) — `Hunt2026`

*The selection function of the Gaia DR3 open cluster census.* A&A **706**, A341. [DOI](https://doi.org/10.1051/0004-6361/202557781) · [Full text](https://arxiv.org/pdf/2510.18343).

**Summary and use.** Injects artificial clusters into Gaia fields and fits a generalized logistic cluster-detection model, accounting for observable member counts, parallax error, field density and detection significance (§§2–3, Fig. 2). This is already **cluster-level** selection modelling. Its target is a defined Gaia pipeline; its fitted coefficients are not a calibration for publication of regions in the heterogeneous W13 compilation.

### Shen et al. (2026) — `Shen2026`

*IMF-aware \(N\)-body forward modelling of membership selection functions for young open clusters.* [Full-text preprint](https://arxiv.org/pdf/2610.25200).

**Summary and use.** For 35 nearby open clusters (roughly \(\lesssim100\) Myr, \(\lesssim600\) pc), simulates three IMF slopes, constructs mock Gaia observations with field stars, and uses HDBSCAN to recover members (§§2–3, Fig. 1). Faint stars have lower completeness and the corrections depend on the assumed IMF and cluster structure (§§4–5). This is IMF-aware **stellar membership** recovery for selected clusters, rather than a model for whether a region enters W13. Cite all authors from the preprint metadata if needed: Shen, Liu, Zheng, Wang, Pang, Zhang, Tian and Xiang.

### Zhou, Dib & Kroupa (2026) — `Zhou2026`

*Origin of open clusters revealed by the evolution of the \(m_{\max}\)–\(M_{\rm ecl}\) relation.* MNRAS **547**, stag504. [DOI](https://doi.org/10.1093/mnras/stag504) · [Full text](https://arxiv.org/pdf/2603.11782).

**Summary and use.** Compares present-day Gaia open-cluster maximum and photometric cluster mass across age strata with simulations of individual clusters and coalescing subclusters (§§2–3, Figs. 2, 5–6). Observations are selected with median age **greater than 5 Myr** and a cut on maximum-star mass uncertainty. The results motivate controlling for age; they do not measure a drift coefficient within W13's 0–5 Myr subset or establish 5 Myr as a physically sharp boundary.

### Oh & Kroupa (2012) — `OhKroupa2012`

*The influence of stellar-dynamical ejections and collisions on the relation between the maximum-star and star-cluster-mass.* [DOI](https://doi.org/10.1111/j.1365-2966.2012.21152.x) · [Full text](https://arxiv.org/pdf/1204.5474).

**Summary and use.** Direct \(N\)-body models to \(\sim3\) Myr show that stellar evolution, collisions and ejection can alter the maximum. Ejection of the initial most massive star is rare in many configurations and reaches 20% in one compact, segregated binary-rich model; rich clusters can retain a similarly massive second star (§§3–5, Fig. 4, Table 3). The suite imposes an initial maximum relation, so it does not demonstrate that ejection generates the W13 median deficit under random sampling. Use as an untested alternative mechanism, not a quantitative explanation. The old notes misattributed this arXiv paper to Banerjee & Kroupa.

### Grudić et al. (2023) — `Grudic2023`

*Does God Play Dice with Star Clusters?* Open Journal of Astrophysics **6**, 48. [DOI](https://doi.org/10.21105/astro.2307.00052) · [Full text](https://arxiv.org/pdf/2307.00052).

**Summary and use.** The STARFORGE suite's 100 low-mass cloud realizations have a stacked upper truncation around \(28\,M_\odot\); another larger-cloud calculation reaches much higher masses. Massive stars start forming earlier and finish later on average (§§2–3, Figs. 1–2, §5). The authors find stochastic sampling can approximate completed populations **if** the slope and cutoff are allowed to vary appropriately. This motivates considering a variable upper tail without identifying an optimal-sampling law or explaining the high-mass W13 signal; \(28\,M_\odot\) is not a universal bound.

## Bayesian, simulation and IMF precedents

### Li et al. (2026) — `Li2026`

*Evolution of the stellar mass function in open clusters from a universal and unsegregated initial state.* ApJL **1005**, L24. [DOI](https://doi.org/10.3847/2041-8213/ae78cc) · [Full text](https://arxiv.org/pdf/2606.05762).

**Summary and use.** Fits Gaia colour–magnitude diagrams of 163 open clusters with Bayesian MiMO, explicitly mixing in unresolved binaries and field stars. The fitted quantity is a stellar MF slope for \(m\ge0.5\,M_\odot\); the younger-than-300-Myr subset has mean slope \(-2.29\) and estimated intrinsic scatter 0.17 in the convention \(dN/dm\propto m^\alpha\) (§§2.2–3.1, Fig. 1). This is a Bayesian IMF/MF precedent, not a fit to the maximum or a comparison of sampling laws. “Low-mass slope” alone misdescribes its fitted mass range.

### Dib (2014) — `Dib2014`

*Testing the universality of the IMF with Bayesian statistics: young clusters.* [DOI](https://doi.org/10.1093/mnras/stu1521) · [Full text](https://arxiv.org/pdf/1405.3287v2).

**Summary and use.** Fits alternative IMF functional forms to resolved stellar masses in eight young Galactic clusters with MCMC; tests completeness effects and propagates individual stellar mass errors where available (ONC, §§4, 7, 9). A clear precedent for Bayesian inference of IMF parameters in young clusters. The likelihood uses the individual stellar census rather than cluster maxima as the population-level observable.

### Ashworth et al. (2017) — `Ashworth2017`

*Exploring the IMF of star clusters: a joint SLUG and LEGUS effort.* [DOI](https://doi.org/10.1093/mnras/stx935) · [Full text](https://arxiv.org/pdf/1705.02980).

**Summary and use.** Infers ages, masses, extinctions and high-mass IMF slopes from stochastic photometric modelling of NGC 628 clusters (§§3–5, Figs. 8–9). The mass–slope degeneracy makes results prior-sensitive; Hα primarily helps constrain age and extinction. This is an example of a different measurable quantity producing a different identifiability problem; it does not establish the slope–cutoff posterior geometry of W13.

### Popescu & Hanson (2014) — `PopescuHanson2014`

*The Range of Variation of the Mass of the Most Massive Star in Stellar Clusters Derived from 35 Million Monte Carlo Simulations.* ApJ **780**, 27. [DOI](https://doi.org/10.1088/0004-637X/780/1/27) · [Full text](https://arxiv.org/pdf/1311.5264).

**Summary and use.** MASSCLEAN produces distributions of maxima at cluster mass across 35 million synthetic clusters. It contrasts definitions of the characteristic or realized maximum and shows when the assumed stellar ceiling matters (§§2–4, 6). It is a Monte Carlo precedent for comparing a distribution rather than a single curve. Its MIMFS sampling is mass-constrained and should not be equated with W13's fixed-membership null.

### Gjergo, Zhang & Kroupa (2026) — `Gjergo2026`

*The Initial Mass Function as the Equilibrium State of a Variational Process: why the IMF cannot be sampled stochastically.* [Full text](https://arxiv.org/pdf/2601.20998).

**Summary and use.** Derives a deterministic ordered mass sequence under a maximum-entropy construction with specified fragmentation, normalization and total-mass constraints (§§2, 4). Useful as a modern theoretical motivation for testing deterministic optimal sampling. The derivation is conditional on its construction; it does not independently show that the W13 high-mass clusters select that mechanism.

### Mints (2011) — `Mints2011`

*First, Second, and Third Massive Stars in Open Clusters.* ApJ **729**, 24. [DOI](https://doi.org/10.1088/0004-637X/729/1/24) · [Full text](https://arxiv.org/pdf/1012.4301).

**Summary and use.** Simulates random, constrained and sorted samples to estimate cluster membership and mass from the top three order statistics. In these models the third-highest mass is less sensitive to the assumed ceiling and sampling prescription and gives more precise estimates than the first (§§2, 4–5). A precedent for richer diagnostics or independent mass estimates; it does not validate any estimator used in Gate 4.

### Oey & Clarke (2005) — `OeyClarke2005`

*Statistical Confirmation of a Stellar Upper Mass Limit.* ApJ **620**, L43. [Full text](https://arxiv.org/pdf/astro-ph/0501135).

**Summary and use.** Derives finite-sample maximum statistics and uses OB samples to argue for an upper truncation, roughly \(120\)–\(200\,M_\odot\) for the adopted slope (§§2–4, Figs. 2–3). Section 3.2 and Fig. 3 also use a KS check of the conditional maximum probabilities against uniformity for candidate ceilings. This is an earlier precedent for the percentile diagnostic, alongside the more direct selection-aware application by Maschberger & Clarke (2008).

### Figer (2005) — `Figer2005`

*An upper limit to the masses of stars.* Nature **434**, 192. [DOI](https://doi.org/10.1038/nature03293) · [Full text](https://arxiv.org/pdf/astro-ph/0503193).

**Summary and use.** The Arches mass function lacks stars above an inferred initial mass of about \(130\,M_\odot\) despite a non-truncated extrapolation predicting many; the analysis argues for a ceiling near \(150\,M_\odot\) (mass-function and probability figures). Cite as observational motivation for the historical convention, conditional on the adopted mass calibration and mass function.

### Crowther et al. (2010) — `Crowther2010`

*The R136 star cluster hosts several stars whose individual masses greatly exceed the accepted \(150\,M_\odot\) stellar mass limit.* MNRAS **408**, 731. [DOI](https://doi.org/10.1111/j.1365-2966.2010.17167.x) · [Full text](https://arxiv.org/pdf/1007.3284).

**Summary and use.** Spectroscopy and evolutionary models imply initial masses of about \(165\)–\(320\,M_\odot\) for four R136 stars. Monte Carlo comparisons for R136 and NGC 3603 find a tentative ceiling near \(300\,M_\odot\) consistent with their inferred stellar masses (stellar-parameter tables, §6, conclusions). With Figer and Oey & Clarke, this makes \(150\,M_\odot\) a defensible comparison convention rather than an established universal constant. Do not equate evolutionary initial-mass estimates with direct measurements of a universal cutoff.
