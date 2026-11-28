# Literature Review Context — Maximum Stellar Mass vs. Cluster Mass

* **Prepared:** 2026-11-09
* **Revised:** 2026-11-10 — Gate 1 (novelty) completed; see `2-gate1-novelty-memo.md`. Corrections applied in §1, §2, §3.1, §3.2, §3.4, §7, §8 and the Appendix.
* **Purpose:** Hand-off document for continuing the literature review in a new session.
* **Evidence status:** Based on arXiv abstracts and arXiv HTML (ar5iv) tables. Full texts have **not** been read yet; all claims below must be verified against the papers during the literature review. Items marked `[verify]` have arXiv metadata only.

**Gate 1 result: PASS.** No paper satisfies (a) a population-level fit to \(m_{\max}\)–\(M_{\rm ecl}\), (b) an explicit selection model, and (c) a comparison of ≥2 sampling hypotheses. The contribution is reframed in §1.3.

---

## 1. Final direction

### Working title options
- *Is there a maximum stellar mass? A selection-aware Bayesian test of the \(m_{\max}\)–\(M_{\rm ecl}\) relation*
- *Random or optimal? Reconciling competing interpretations of the maximum stellar mass–cluster mass relation*

### Research question
> Which generative model — random sampling from a universal IMF, optimal/sorted sampling, or a universal upper mass limit — best describes the published \(m_{\max}\)–\(M_{\rm ecl}\) data once measurement uncertainties and sample selection are modelled explicitly?

### Scope
- **Observable:** the mass of the most massive star, \(m_{\max}\), in a young star cluster or star-forming region, and the total stellar mass of that cluster, \(M_{\rm ecl}\) (or membership number \(n\)).
- **Population:** Galactic young clusters/embedded regions (primary), with extragalactic LEGUS clusters as an optional consistency check.
- **Not in scope:** resolved IMF measurements below \(\sim 1\,M_\odot\); globular clusters; detailed stellar-evolution modelling of individual stars.

### Intended contribution
1. A **hierarchical Bayesian model comparison** of the competing sampling models.
2. An explicit **selection model** for how clusters enter published compilations.
3. A **sensitivity map** showing which conclusions survive changes in sample, IMF slope, upper mass limit, and error model.
4. A reproducible data table and open analysis code.

The framing is a **reconciliation**: the literature disagrees, and the disagreement is statistical (sample choice, definitions, error treatment, selection), not instrumental.

### Contribution framing after Gate 1 (2026-11-10)

**Drop** "we test whether sampling is random" — done repeatedly since 2004. **Adopt:**

> *We quantify the identifiability of the \(m_{\max}\)–\(M_{\rm ecl}\) relation: how much of the apparent signal is sampling, how much is selection, and how much is genuinely unconstrained.*

Three novelty claims, each defensible against the literature found in Gate 1:

1. **First hierarchical Bayesian treatment** of the \(m_{\max}\)–\(M_{\rm ecl}\) problem — posterior over \((M_{\rm up}, \alpha, \sigma_{\rm int})\) plus Bayes factors between sampling schemes.
2. **First explicit selection model** for the Galactic compilation — the ingredient both camps omit.
3. **An identifiability map rather than a verdict** — the honest answer to a degeneracy the IGIMF camp has already conceded in print (Weidner et al. 2014, `arXiv:1404.1075`).

**Scope of the claim.** The paper does **not** claim to be first to compare sampling models: Zinnkann et al. (2026, A&A 709, A4) perform a binned \(\chi^2\) comparison. It claims to be first to (i) treat the problem as hierarchical Bayesian inference, (ii) model selection explicitly, and (iii) quantify identifiability. State this in the abstract, not buried.

**Degeneracy, operationally.** Two hypotheses predict nearly the same catalogue, so the likelihood is flat along a ridge and the Bayes factor is \(\approx 1\). Three stacked mechanisms: (i) the \(m_{\max}\)–\(M_{\rm ecl}\) trend is automatic under random sampling; (ii) publication selection truncates the catalogue from below in \(m_{\max}\); (iii) \(M_{\rm up}\) and \(\alpha\) trade off in the sparse upper tail.

---

## 2. The gap being explored

The published literature contains mutually inconsistent conclusions drawn from overlapping data:

| Claim | Source |
|---|---|
| Observed \(m_{\max}\) sample is inconsistent with random sampling from a universal IMF at **99.9% confidence**; supports a cluster-mass-dependent upper IMF (IGIMF) | Weidner, Kroupa & Pflamm-Altenburg (2013) |
| Random sampling rejected at \(p \sim 2\times10^{-7}\) (\(10^2\)–\(10^3\,M_\odot\)) and \(p \sim 3\times10^{-9}\) (\(>10^3\,M_\odot\)); \(\sim 25\,M_\odot\) plateau over \(10^3\)–\(4\times10^3\,M_\odot\) | Weidner, Kroupa & Bonnell (2010), `arXiv:0909.1555` |
| No striking deviation from random drawing; earlier claims are sensitive to target selection | Maschberger & Clarke (2008) |
| \(m_{\max}\) is a random variable; neither \(N\) nor \(M_{\rm ecl}\) is a valid IMF scaling factor; the "characteristic" maximum is not the actual maximum | Cerviño, Román-Zúñiga, Luridiana & Bayo (2013), `arXiv:1303.7237` |
| Observed dispersion is *far smaller* than stochastic-sampling mocks; favours significant self-regulation | Yan, Jerabkova & Kroupa (2022), `arXiv:2211.13244` |
| Upper IMF is **universal**, with no dependence on cluster mass (H\(\alpha\) photometry, 375 clusters, 5 galaxies) | Jung, Calzetti, Messa, Heyer et al. (2023), `arXiv:2307.15831` |
| **Optimal sampling** fits extragalactic clusters; pure random sampling does not (`galIMF`, binned \(\chi^2\), 160 model clusters) | Zinnkann, Jerabkova, Yan, Kroupa et al. (2026), A&A 709, A4, `arXiv:2603.24697` |
| Stacked IMF truncates at \(\sim 28\,M_\odot\), well below \(M_{\rm up}\sim 100\)–\(150\,M_\odot\); formation sequence is not random | Grudić, Offner, Guszejnov & Faucher-Giguère (2023), `arXiv:2307.00052` |

**Correction (2026-11-10).** The two LEGUS rows are **not** one collaboration contradicting itself. `2307.15831` is Jung, Calzetti, Messa, Heyer et al.; `2603.24697` is Zinnkann, Jerabkova, Yan, Kroupa et al. Two different groups, two different methods (H\(\alpha\) photometry vs. `galIMF` modelling), overlapping data. The earlier framing of a "LEGUS contradiction" was inaccurate and has been replaced.

These cannot all be correct under the same assumptions. Candidate explanations to test:

- **Different samples:** Galactic embedded regions vs. extragalactic Hα-selected clusters.
- **Different definitions of \(M_{\rm ecl}\):** embedded mass vs. present-day bound mass vs. photometric mass.
- **Different sampling algorithms:** random, mass-constrained, sorted/optimal.
- **Different error treatments:** many analyses treat \(M_{\rm ecl}\) as exact or use one-sided errors.
- **Selection effects:** clusters are often discovered *because* they contain a massive star, biasing the \(m_{\max}\)–\(M_{\rm ecl}\) plane.

### 2.1 Gate 1 outcome (2026-11-10)

The gap **survives** a targeted search: no published paper satisfies (a) a population-level fit to \(m_{\max}\)–\(M_{\rm ecl}\), (b) an explicit selection model, and (c) a comparison of ≥2 sampling hypotheses. Full protocol and evidence in `2-gate1-novelty-memo.md`.

The gap is now documented from the opposing side. Weidner et al. (2014, `arXiv:1404.1075`) write that the disagreement rests on:

> "a high degree of degeneracy between expectations from random sampling and those from the \(m_{\max}\)–\(M_{\rm ecl}\) relation", and on "interpreting \(m_{\max}\) as a truncation mass in a randomly sampled IMF."

Nobody has quantified that degeneracy. **That quantification is the contribution** — see §1.3.

**Consequence for the model:** `arXiv:2603.11782` (2026) studies the age evolution of \(m_{\max}\)–\(M_{\rm cluster}\) using Gaia DR3 open clusters. Age is therefore a **required** part of the model, not an optional systematic — either restrict to \(\lesssim 5\) Myr or model the drift.

---

## 3. Literature landscape

### 3.1 Core \(m_{\max}\)–\(M_{\rm ecl}\) papers

| Paper | Key content | Evidence status |
|---|---|---|
| **Weidner, Kroupa & Pflamm-Altenburg (2013)**, MNRAS **434**, 84, DOI 10.1093/mnras/stt1002, `arXiv:1306.1229` | Introduces a dispersion-based test. Claims observed \(m_{\max}\) is inconsistent with random sampling at 99.9% confidence. Finds 76% of scatter explained by observational uncertainties; true physical scatter may be small. Argues data are consistent with the local IGIMF. **Table 4** is the main data compilation. | Abstract read; Table 4 inspected |
| **Maschberger & Clarke (2008)**, MNRAS **391**, 711, DOI 10.1111/j.1365-2966.2008.13903.x, `arXiv:0808.4089` | New compilation of \(m_{\max}\) vs. membership number \(n\). Shows the observed distribution is strongly affected by target selection. Provisional conclusion: data do **not** show a striking deviation from random drawing. Sample explicitly described as neither complete nor unbiased. **Appendix B** contains the data. | Abstract read; Appendix B inspected |
| **Weidner & Kroupa (2006)**, MNRAS 365, 1333 | Original \(m_{\max}\)–\(M_{\rm ecl}\) compilation and random-sampling predictions. Source of part of the Maschberger & Clarke sample. | Referenced only — verify |
| **Weidner, Kroupa & Bonnell (2010)**, `arXiv:0909.1555` | Major precursor, previously missing from this file. Literature compilation split into \(M_{\rm ecl} < 10^2\), \(10^2\)–\(10^3\), \(>10^3\,M_\odot\). Finds a \(\sim 25\,M_\odot\) plateau over \(10^3\)–\(4\times10^3\,M_\odot\) and rejects random sampling at \(p \sim 2\times10^{-7}\) and \(p \sim 3\times10^{-9}\). Attributes the effect to feedback vs. cloud-core binding energy. | Abstract read `[verify]` full text |
| **Clarke & Maschberger (2010)**, `arXiv:1009.0100` | Conference review. Emphasises sensitivity to selection biases and cluster ages. No compelling evidence for non-random selection in low-mass clusters; possibly anomalously low \(m_{\max}\) in clusters with more than a few thousand stars. Recommends direct statistical tests for truncation of the upper IMF. | Abstract read |
| **Banerjee & Kroupa (2012)**, `arXiv:1204.5474` | N-body study of how stellar-dynamical ejections and collisions affect the \(m_{\max}\)–\(M_{\rm ecl}\) relation. Relevant systematic for any forward model. | Abstract read |
| **Weidner et al. (2014)**, MNRAS **441**, 3348, `arXiv:1404.1075` | Sampling methods and the \(m_{\max}\)–\(M_{\rm ecl}\) relation in NGC 4214. **Key for this project:** admits "a high degree of degeneracy between expectations from random sampling and those from the \(m_{\max}\)–\(M_{\rm ecl}\) relation", and that the disagreement partly stems from "interpreting \(m_{\max}\) as a truncation mass in a randomly sampled IMF." This is the IGIMF camp conceding the identifiability problem. | Abstract read |
| **Cerviño, Román-Zúñiga, Luridiana & Bayo (2013)**, `arXiv:1303.7237` | Sharpest statistical critique of the field's practice. Shows \(m_{\max}\) is a random variable, that neither \(M_{\rm ecl}\) nor \(N\) can serve as an IMF scaling factor, and that the "characteristic" maximum from \(N\int_{m_{\max}}^{M_{\rm up}}\phi\,dm = 1\) is not the actual maximum. **Must anchor the definitions section.** | Abstract read `[verify]` full text |
| **Yan, Jerabkova & Kroupa (2022)**, A&A **670**, A151 (2023), `arXiv:2211.13244` | Current strongest pro-IGIMF argument (59 citations). Compares the *tightness* of the observed \(m_{\max}\)–\(M_{\rm ecl}\) distribution with stochastically sampled mocks; finds mock dispersion far exceeds observed. Concludes significant self-regulation, **conditional on the literature uncertainties being correct** — which is precisely where a selection model bites. | Abstract read |

### 3.2 Extragalactic (LEGUS) work

| Paper | Key content | Evidence status |
|---|---|---|
| **Jung, Calzetti, Messa, Heyer et al. (2023)** — "LEGUS 2023", `arXiv:2307.15831` | 375 young, compact clusters in five nearby galaxies (NGC 1313, 1705, 4395, 4449, 7793), ages \(\lesssim 4\) Myr, masses \(>500\,M_\odot\). Uses Hα luminosity as a proxy for ionizing photon rate. Finds **no dependence of the upper IMF on cluster mass** → universal upper end. Cluster catalogue selected independently of Hα emission, removing a potential bias. | Abstract read; Tables 1–2 inspected |
| **Zinnkann, Jerabkova, Yan, Kroupa, Ostermann, Gjergo, Hasani Zonoozi, Haghi & Pflamm-Altenburg (2026)** — "LEGUS 2026", A&A 709, A4, DOI 10.1051/0004-6361/202556969, `arXiv:2603.24697` | Models 160 clusters (\(M_{\rm ecl} = 10^{2.5}\)–\(10^{5}\,M_\odot\), 1–4 Myr, \(Z \in \{0.004, 0.008, 0.014\}\)) with `galIMF` + PARSEC/COLIBRI + Pegase, **optimal sampling**. Compares to the 2023 H\(\alpha\) sample with a **binned \(\chi^2\)** test. Finds optimal sampling consistent and pure random sampling not. Contamination handled by adding 10% extra stars as a "controlled sensitivity test". **Closest comparator to this project.** | Abstract read; PDF excerpt read |

**Correction (2026-11-10).** These are **not the same collaboration**. The 2023 paper is the Calzetti/LEGUS team using H\(\alpha\) photometry; the 2026 paper is the Kroupa group using `galIMF` modelling of overlapping data. The earlier "LEGUS contradicts itself" framing was wrong.

**Important caveat:** LEGUS measures \(m_{\max}\) *indirectly* via H\(\alpha\) luminosity, not by resolving individual stars. It is not directly comparable to Galactic spectroscopic \(m_{\max}\). Any combined analysis must model this difference explicitly.

**What Zinnkann et al. (2026) does *not* do** (the increment this project must claim): no likelihood, no hierarchical treatment of measurement errors, no selection function, no Bayes factors, no Galactic data. Its \(\chi^2\) is binned and frequentist.

### 3.3 Cluster catalogues and selection functions

| Paper | Key content | Evidence status |
|---|---|---|
| **Hunt & Reffert (2023)**, A&A 673, A114, `arXiv:2303.13424` | Gaia DR3 all-sky open-cluster catalogue: 7,167 clusters, 4,105 high-reliability; membership lists, ages, extinctions, distances. Data available via CDS / Google Drive. | Abstract read |
| **Hunt & Reffert (2024)**, A&A, DOI 10.1051/0004-6361/202348662, `arXiv:2403.05143` | Completeness-corrected photometric masses for 6,956 clusters; 5,647 compatible with bound clusters; 3,530 in a high-quality sample. Largest Milky Way cluster-mass catalogue to date. **No \(m_{\max}\).** | Abstract read |
| **Hunt et al. (2026)**, A&A 706, A341, `arXiv:2510.18343` | Selection function of the Hunt & Reffert Gaia DR3 cluster census. Logistic detectability model based on number of stars, parallax error, Gaia data density, significance threshold. Open-source Python package and raw injection–retrieval data. | Abstract read |
| **Molina et al. (2024)**, A&A 686, A118, `arXiv:2311.09089` | Masses and wind luminosities for 387 local young (\(<30\) Myr) Gaia DR2 clusters. Masses inferred assuming a Kroupa IMF and a cluster-mass-dependent maximum stellar mass — **not** direct \(m_{\max}\) measurements. Useful for context, not as primary data. | Abstract read |
| **Shen, Liu, Zheng, Wang, Pang & Zhang (2026)**, `arXiv:2610.25200` | **Closest selection-function precedent.** IMF-aware N-body forward modelling of *membership* selection functions: simulates clusters with \(\alpha_2 = -2.7, -2.3, -1.9\), converts to synthetic Gaia photometry, adds mock field populations, recovers members with HDBSCAN. Applied to 35 young open clusters (\(\lesssim 100\) Myr, \(\lesssim 600\) pc). Quantifies completeness and contamination vs. magnitude. | Abstract read `[verify]` full text |
| **Hunt (2025)**, A&A 699, A273 | Completeness of the open cluster census towards the Galactic anticentre. | Abstract-level only |
| **Cantat-Gaudin (2024)**, EAS proceedings | What is the selection function of the cluster catalogue? | Abstract-level only |

**Selection-function state of the art (2026-11-10).** The field now forward-models selection at the **stellar-membership** level (Shen et al. 2026) and at the **catalogue-completeness** level for Gaia open clusters (Hunt et al. 2025/2026; Cantat-Gaudin 2024). **Nobody models selection at the cluster-inclusion level for an \(m_{\max}\) compilation** — which is the only stage that can manufacture the apparent \(m_{\max}\)–\(M_{\rm ecl}\) relation. This is the precise form of novelty claim (2) in `2-gate1-novelty-memo.md` §6.

### 3.4 Reviews and background

| Paper | Key content | Evidence status |
|---|---|---|
| **Kroupa et al. (2024)**, "The initial mass function of stars", `arXiv:2410.07311` | Encyclopedia chapter. Reviews IMF measurement, multiplicity, dynamics, and the distinction between the stellar IMF and the galaxy-wide IMF (gwIMF). Useful for definitions and current consensus. | Abstract read |
| **Kroupa (2001)**, MNRAS 322, 231 | Canonical two-part power-law IMF. | Referenced only — verify |
| **Salpeter (1955)**, ApJ 121, 161 | Original power-law IMF, slope \(2.35\). | Referenced only — verify |
| **Oey & Clarke (2005)**, ApJ 620, L43 | Analytic distribution of the maximum stellar mass under random drawing. | Referenced only — verify |
| **Selman & Melnick (2008)** | Analytic/numerical treatment of the maximum mass distribution. | Referenced only — verify |
| **Pflamm-Altenburg, Weidner & Kroupa (2007)**, ApJ 671, 1550 | IGIMF framework. | Referenced only — verify |
| **Figer (2005)** | Commonly cited \(\sim 150\,M_\odot\) upper limit. | Referenced only — verify |
| **Crowther et al. (2010)** | R136a1 and the \(\sim 200\)–\(300\,M_\odot\) very massive stars. | Referenced only — verify |

### 3.5 New entrants found in Gate 1 (2025–2026)

These were absent from the original hand-off and must appear in the review.

| Paper | Key content | Why it matters here | Status |
|---|---|---|---|
| `arXiv:2601.20998` (2026) — "The IMF as the Equilibrium State of a Variational Process" | Derives optimal sampling from a maximum-entropy argument; states the IMF *cannot* be sampled stochastically. Ships `pyIGIMF` (`github.com/egjergo/pyIGIMF`). | Current theoretical statement of the deterministic camp; `pyIGIMF` supersedes `galIMF` as the H1 forward model. | Abstract read `[verify]` authors |
| `arXiv:2603.11782` (2026) — "Origin of open clusters revealed by the evolution of the \(m_{\max}\)–\(M_{\rm ecl}\) relation" | Gaia DR3 open clusters; relation drifts with age; N-body tests of gas expulsion vs. subcluster coalescence. | **Threat and input:** age evolution is now a required part of the model. | Abstract read `[verify]` authors |
| `arXiv:2606.05762` (2026) | Bayesian forward-modelling of the MF in 163 open clusters with completeness, binarity, contamination. Finds universal \(\alpha \approx -2.29\) for \(M \geq 0.5\,M_\odot\). | **Closest methodological precedent.** Same machinery, different observable (low-mass slope, not \(m_{\max}\)). Must be cited and differentiated. | Abstract read `[verify]` authors |
| `arXiv:2606.25263` (2026) | Gemini/GMOS spectroscopy of 11 young clusters in NGC 1313; IMF slopes with Monte Carlo treatment of stochastic sampling. | Possible additional cross-check data; small \(N\). | Abstract read `[verify]` authors |
| `arXiv:2606.09999` (2026) | Semi-deterministic sampling scheme for simulations; reproduces the \(m_{\max}\)–\(M_{\rm ecl}\) relation and agrees with optimal sampling. | Shows the debate has moved into simulation sub-grid physics. | Abstract read `[verify]` authors |
| `arXiv:2509.06886` (2025) — "Cosmic Threads" | White paper on the sIMF from star birth to galaxies: core mass function, multiplicity, environment dependence. | Best current source for definitions and the sIMF/gIMF distinction. | Abstract read |
| `arXiv:1405.3287` (2014) — "Testing the universality of the IMF with Bayesian statistics: young clusters" | Bayesian posteriors on IMF parameters for 8 resolved young clusters, with completeness and mass-error treatment. | Demonstrates the Bayesian approach but per-cluster and resolved; not \(m_{\max}\)–\(M_{\rm ecl}\). | Abstract read `[verify]` authors |
| `arXiv:1705.02980` (2017) — SLUG + LEGUS | Bayesian formalism in SLUG; posterior on mass, age, extinction and upper-IMF slope from photometry. | Shows the degeneracy between \(\alpha_3\) and cluster mass explicitly. | Abstract read `[verify]` authors |
| `arXiv:1311.5264` (2013) — MASSCLEAN | \(3.5\times10^7\) Monte Carlo clusters; predicts a *range* of \(m_{\max}\) rather than a single value, independent of \(M_{\rm up}\) for unsaturated clusters. | Important Monte Carlo precedent; the "range not a value" point matters for the likelihood design. | Abstract read `[verify]` authors |

---

## 4. Data inventory

### 4.1 Primary sample — Weidner et al. (2013), Table 4

- **Size:** at least 132 numbered rows; exact count to confirm.
- **Columns:** row number; designation; \(M_{\rm ecl}\) [\(M_\odot\)] with asymmetric errors; \(m_{\max,\rm obs}\) [\(M_\odot\)] with errors; age [Myr]; distance [kpc]; number of stars above or within a stated mass limit; identifier; spectral type of the most massive star.
- **Coverage:** Galactic embedded clusters and star-forming regions, plus a few Local Group objects (e.g. LH 118, NGC 2103 in the LMC).
- **Access:** full table in the arXiv HTML (`ar5iv.labs.arxiv.org/html/1306.1229`) and in the arXiv LaTeX source (`export.arxiv.org/e-print/1306.1229`).
- **VizieR:** no catalogue confirmed. The earlier lookup used the **wrong identifier** — `J/MNRAS/436/3305` refers to a different MNRAS volume. Weidner+2013 is MNRAS **434**, 84, so the correct catalogue ID would be `J/MNRAS/434/84`. That ID was not re-tested; do not rely on VizieR, parse the arXiv source.
- **Missing data:** some rows have no spectral type, only lower limits on star counts, or no \(m_{\max}\) error. Decide on an explicit inclusion rule.

### 4.2 Cross-check sample — Maschberger & Clarke (2008), Appendix B

- **Size:** approximately 90 rows; exact count to confirm.
- **Columns:** cluster name; \(m_{\max}\) [\(M_\odot\)]; membership number \(n\); literature reference code.
- **Coverage:** Taurus-Auriga, Orion, Ophiuchus, IC 348, NGC 2024, Mon R2, NGC 2264, NGC 6530, embedded IRAS sources, etc.
- **Access:** full table in the arXiv HTML (`ar5iv.labs.arxiv.org/html/0808.4089`).
- **Use:** independent check on the Weidner et al. sample; tests robustness to sample choice. Note the different independent variable (\(n\), not \(M_{\rm ecl}\)).

### 4.3 Extragalactic extension — LEGUS

- **Size:** 375 clusters across five galaxies.
- **Columns (published):** cluster ID, galaxy, mass, age, \(E(B-V)\), Hα luminosity, morphological class.
- **Access:** HST/MAST and the Hubble Legacy Archive; published tables in the LEGUS papers.
- **Caveat:** \(m_{\max}\) is inferred from Hα, not resolved. Only usable as a consistency check or as a separate likelihood component with its own forward model.

### 4.4 Modern cluster masses — Hunt & Reffert

- **Size:** 6,956 clusters with masses; 3,530 high-quality bound clusters.
- **Access:** CDS / Google Drive links in the papers; selection-function package at `github.com/emilyhunt/hr_selection_function`.
- **Caveat:** present-day bound-cluster masses, not embedded masses; **no \(m_{\max}\)**. Useful for the cluster mass function, completeness limits, and selection-function methodology, not as a direct \(m_{\max}\)–\(M_{\rm ecl}\) sample.

### 4.5 Data readiness scorecard

| Item | Status |
|---|---|
| Galactic \(m_{\max}\)–\(M_{\rm ecl}\) compilation | ✅ Available in arXiv source |
| Independent Galactic cross-check | ✅ Available in arXiv source |
| Machine-readable CSV | ⚠️ Must be extracted/transcribed |
| Extragalactic LEGUS sample | ✅ Public, but indirect \(m_{\max}\) |
| Selection function for Galactic compilations | ❌ Must be modelled — this is part of the contribution |
| Modern homogeneous cluster masses | ✅ Available, but no \(m_{\max}\) |

---

## 5. Methodology

### 5.1 Definitions to fix before modelling

1. **Random sampling:** fix the number of stars \(N_{\rm ecl}\), draw each mass independently from the IMF, and record the maximum. The analytic distribution is
   \[
   p(m_{\max}) = N_{\rm ecl}\left[\int_{m_{\min}}^{m_{\max}}\xi(m')\,dm'\right]^{N_{\rm ecl}-1}\xi(m_{\max}),
   \]
   as given in Maschberger & Clarke (2008), Appendix A.
2. **Mass-constrained sampling:** fix \(M_{\rm ecl}\) and draw stars until the total mass is reached. Weidner et al. (2013) argue this changes the effective IMF and is **not** scale-free; it should not be confused with random sampling.
3. **Sorted/optimal sampling:** draw \(N_{\rm ecl}\) stars, sort by mass, and assign the most massive star according to the \(m_{\max}\)–\(M_{\rm ecl}\) relation. This is the IGIMF-style model.
4. **\(M_{\rm ecl}\):** embedded cluster mass (stars + gas) vs. present-day stellar mass. Published values are model-dependent; treat them as noisy measurements, not truth.
5. **\(m_{\max}\):** present-day most massive star. Affected by age, binarity, unresolved multiples, and dynamical ejections.
6. **\(n\) vs. \(M_{\rm ecl}\):** Maschberger & Clarke convert to \(n\) down to \(0.08\,M_\odot\); Weidner et al. use \(M_{\rm ecl}\) down to \(0.01\,M_\odot\) and convert to membership. Any merged sample must use one convention consistently.
7. **What \(m_{\max}\) *is*, statistically (Cerviño et al. 2013, `arXiv:1303.7237`):** the observed \(m_{\max}\) is a **random variable**, not a parameter. The quantity obtained from \(N\int_{m_{\max}}^{M_{\rm up}}\xi\,dm = 1\) is a *characteristic* maximum, not the actual maximum of a realisation. Neither \(N\) nor \(M_{\rm ecl}\) is a valid IMF scaling factor. The likelihood must therefore be built on \(p(m_{\max}\mid N)\) or \(p(m_{\max}\mid M_{\rm ecl})\), not on an algebraic inversion. This resolves a systematic ambiguity in the earlier literature and must be stated explicitly.

### 5.2 Competing generative models

| Model | Description | Prediction |
|---|---|---|
| **H0: random + universal IMF** | \(N_{\rm ecl}\) stars drawn independently from a universal IMF with fixed upper limit \(M_{\rm up}\) | \(m_{\max}\) scattered around the random-sampling centiles; no residual \(M_{\rm ecl}\) dependence after accounting for \(N_{\rm ecl}\) |
| **H1: optimal/sorted sampling** | \(m_{\max}\) follows a deterministic \(m_{\max}\)–\(M_{\rm ecl}\) relation (IGIMF-style) | Small intrinsic scatter around the relation |
| **H2: random + cluster-mass-dependent upper limit** | Random sampling, but \(M_{\rm up}\) increases with \(M_{\rm ecl}\) | Curvature in the \(m_{\max}\)–\(M_{\rm ecl}\) plane; upper envelope rises with \(M_{\rm ecl}\) |
| **H3: random + selection only** | Random sampling plus a selection function that preferentially includes clusters with massive stars | Apparent relation is an artefact; disappears after selection correction |

H3 is the key null model: it asks whether the observed relation can be explained **without** invoking a physical \(m_{\max}\)–\(M_{\rm ecl}\) relation.

### 5.3 Likelihood and priors

- **Likelihood:** for each cluster \(i\), model the observed \((m_{\max,i}, M_{{\rm ecl},i})\) given true values and measurement errors. Use asymmetric errors where published; otherwise assume log-normal.
- **Hierarchical structure:** population-level parameters (IMF slope \(\alpha\), upper limit \(M_{\rm up}\), intrinsic scatter \(\sigma_{\rm int}\), selection parameters) generate cluster-level true values, which generate observations.
- **Priors:**
  - \(\alpha \sim\) narrow around 2.35 (Salpeter), with a sensitivity check over 2.0–2.5.
  - \(M_{\rm up} \sim\) broad, e.g. 100–300 \(M_\odot\), **not** fixed at 150.
  - \(\sigma_{\rm int} \sim\) broad, positive.
  - Selection parameters weakly informative.
- **Identifiability:** \(M_{\rm up}\) and \(\alpha\) are correlated; the upper tail is sparse. Report joint posteriors, not just marginal medians.

### 5.4 Selection model

The compilations are not complete. Model the probability that cluster \(i\) enters the sample as
\[
P_{\rm sel}(m_{\max}, M_{\rm ecl}, \text{age}, \text{distance}, \ldots),
\]
e.g. a logistic function of \(\log m_{\max}\) and \(\log M_{\rm ecl}\), with distance/age covariates. Fit jointly with the population model, or fix it from external completeness estimates and vary it in a sensitivity analysis.

**This is the methodological centrepiece.** Without it, H0 and H3 are indistinguishable.

### 5.5 Inference and model comparison

- **Sampling:** `emcee` or `PyMC` for posterior sampling; `dynesty` or thermodynamic integration for marginal likelihoods.
- **Model comparison:** Bayes factors where feasible; otherwise WAIC/LOO with posterior predictive checks.
- **Cross-validation:** leave-one-cluster-out; compare Galactic vs. LEGUS subsets.
- **Reproducibility:** fixed random seeds, versioned data table, code in the repository.

### 5.6 Validation checks

1. Reproduce the published \(m_{\max}\)–\(M_{\rm ecl}\) figure and the random-sampling centiles from Maschberger & Clarke (2008) and Weidner et al. (2013).
2. Injection–recovery: simulate catalogues with known \(M_{\rm up}\), \(\alpha\), and selection function; confirm the pipeline recovers them.
3. Sensitivity map: vary sample inclusion, \(M_{\rm ecl}\) error model, \(n\)-to-\(M_{\rm ecl}\) conversion, IMF slope, and selection parameters.
4. Cross-check: run the same model on the Maschberger & Clarke sample and compare conclusions.

### 5.7 Expected outputs

- Posterior for \(M_{\rm up}\) and \(\alpha\).
- Posterior model probabilities for H0–H3.
- Selection-corrected \(m_{\max}\)–\(M_{\rm ecl}\) relation.
- Sensitivity map showing which conclusions are robust.
- Reproducible data table and code.

---

## 6. Key pitfalls

1. **Circularity:** \(M_{\rm ecl}\) is often inferred *assuming* an IMF. If the IMF varies, \(M_{\rm ecl}\) is biased. State the assumed conversion explicitly.
2. **Age:** \(m_{\max}\) evolves; the most massive star may already have exploded. Restrict to young clusters (age \(\lesssim\) a few Myr) or model evolution.
3. **Binaries:** unresolved binaries inflate \(m_{\max}\). Weidner et al. (2013) list this as a dominant uncertainty.
4. **Dynamical ejections:** Banerjee & Kroupa (2012) show ejections can lower the present-day \(m_{\max}\).
5. **Heterogeneous data:** different distances, ages, metallicities, and detection methods. Do not treat the compilation as homogeneous without testing.
6. **The 150 \(M_\odot\) limit is an assumption, not a measurement.** Do not fix it.
7. **Sample overlap:** Weidner et al. (2013) and Maschberger & Clarke (2008) share objects. Deduplicate before combining.
8. **Hα vs. spectroscopy:** LEGUS \(m_{\max}\) is indirect. Do not mix it with Galactic spectroscopic \(m_{\max}\) without a forward model for the Hα observable.

---

## 7. Open questions for the literature review

**Status as of 2026-11-10:** Q1 **answered (PASS)**. Q2 **partially answered**. Q3–Q8 still open.

1. ~~**Has a hierarchical Bayesian, selection-aware analysis of \(m_{\max}\)–\(M_{\rm ecl}\) already been published?**~~ **ANSWERED — NO.** 24 search routes (arXiv boolean blocks, **NASA ADS full-text and citation queries**, OpenAlex forward citations of both anchor papers, Semantic Scholar chains). Hard numbers: `full:"mmax-Mecl"` returns **27 ADS records** in total, none an inference paper; `abs:"maximum stellar mass" AND abs:"cluster"` returns **14** papers for 2020–2026; Maschberger & Clarke (2008) has **7** citations since 2020, none testing its objection. Nearest partial overlaps: Zinnkann et al. (2026), Weidner et al. (2013), Yan et al. (2022), Cerviño et al. (2013), Shen et al. (2026). See `2-gate1-novelty-memo.md` §4.
2. **What is the current consensus (2024–2026)?** **Partially answered.** The field has split into two camps rather than converging: the Kroupa group continues to produce deterministic-sampling papers (Yan+2022, Gjergo+2026, Zinnkann+2026), while the stochastic position is now argued mainly from simulations (Grudić+2023) or H\(\alpha\) data (Andrews+2013). No rebuttal to Zinnkann et al. (2026) found yet — re-check at submission time.
3. **Is the \(\sim 150\,M_\odot\) upper limit still standard?** Check the evidence for \(>150\,M_\odot\) objects (R136, NGC 3603, Arches, Westerlund 1). Note Zinnkann et al. (2026) still adopt 150 \(M_\odot\) without new justification.
4. **How should unresolved binaries be modelled?** Look for multiplicity corrections in the \(m_{\max}\) literature. `arXiv:2606.05762` treats binarity explicitly in a Bayesian MF framework — check its prescription.
5. **What selection function is appropriate for the Galactic compilations?** Still open, and now confirmed as the genuine gap: **no paper models the selection function of either Galactic compilation.** Hunt et al. (2026) provides a transferable logistic framework, but for Gaia open clusters, not embedded regions.
6. **Is the LEGUS Hα-based \(m_{\max}\) consistent with the Galactic spectroscopic \(m_{\max}\)?** Still open.
7. **What is the precise definition of "cluster mass" in each source?** Still open. Cerviño et al. (2013) sharpens the question: \(M_{\rm ecl}\) cannot serve as an IMF scaling factor at all.
8. **Are there newer Galactic compilations (2020–2026) that supersede Weidner et al. (2013)?** Partially checked: `arXiv:2603.11782` uses Gaia DR3 open clusters (bound, older); no new embedded-cluster \(m_{\max}\) compilation found. Verify with an ADS pass.

---

## 8. Next steps

1. ~~**Run the targeted searches** in §7 and record whether the gap survives.~~ **DONE 2026-11-10 — gap survives (Gate 1 PASS).**
2. ~~**Run one ADS full-text pass** to close the non-arXiv coverage gap.~~ **DONE 2026-11-10.** Over 20 ADS queries, including `full:"mmax-Mecl"` (27 records), citation queries on both anchor papers, and abstract-level sweeps. Coverage is closed. See `2-gate1-novelty-memo.md` §2 and §4.1.
3. **Read the full texts** of the core papers, in this order: **Zinnkann et al. (2026)** (closest comparator), **Cerviño et al. (2013)** (most likely source of an unanticipated objection), Weidner et al. (2013), Maschberger & Clarke (2008), Yan et al. (2022), Weidner, Kroupa & Bonnell (2010), Grudić et al. (2023), `arXiv:2606.05762`.
4. **Gate 2: extract the two Galactic tables** into CSV, resolve duplicates, document inclusion/exclusion rules, and confirm the selection function must be modelled rather than assumed.
5. **Reproduce the baseline figure** with random-sampling centiles.
6. **Write the model specification** (H0–H3, likelihood, priors, selection function, **age term**) before coding.
7. **Decide on the LEGUS extension** after checking comparability, using Zinnkann et al. (2026) as the reference forward model.

---

## Appendix — Verified source links

- Weidner, Kroupa & Pflamm-Altenburg (2013): `https://arxiv.org/abs/1306.1229`
- Weidner, Kroupa & Bonnell (2010): `https://arxiv.org/abs/0909.1555`
- Maschberger & Clarke (2008): `https://arxiv.org/abs/0808.4089`
- Clarke & Maschberger (2010): `https://arxiv.org/abs/1009.0100`
- Cerviño, Román-Zúñiga, Luridiana & Bayo (2013): `https://arxiv.org/abs/1303.7237`
- Banerjee & Kroupa (2012): `https://arxiv.org/abs/1204.5474`
- Weidner et al. (2014): `https://arxiv.org/abs/1404.1075`
- Yan, Jerabkova & Kroupa (2022): `https://arxiv.org/abs/2211.13244`
- Grudić, Offner, Guszejnov & Faucher-Giguère (2023): `https://arxiv.org/abs/2307.00052`
- Jung, Calzetti, Messa, Heyer et al. (2023) — LEGUS 2023: `https://arxiv.org/abs/2307.15831`
- Zinnkann, Jerabkova, Yan, Kroupa et al. (2026) — LEGUS 2026: `https://arxiv.org/abs/2603.24697`
- Hunt & Reffert (2023): `https://arxiv.org/abs/2303.13424`
- Hunt & Reffert (2024): `https://arxiv.org/abs/2403.05143`
- Hunt et al. (2026) selection function: `https://arxiv.org/abs/2510.18343`
- Molina et al. (2024): `https://arxiv.org/abs/2311.09089`
- IMF review (2024): `https://arxiv.org/abs/2410.07311`

**Added 2026-11-10 (Gate 1):**

- Max-entropy derivation of optimal sampling (2026): `https://arxiv.org/abs/2601.20998`
- Age evolution of \(m_{\max}\)–\(M_{\rm ecl}\) in Gaia DR3 open clusters (2026): `https://arxiv.org/abs/2603.11782`
- Bayesian forward model of the MF in 163 open clusters (2026): `https://arxiv.org/abs/2606.05762`
- Gemini spectroscopy of NGC 1313 clusters (2026): `https://arxiv.org/abs/2606.25263`
- Semi-deterministic sampling in simulations (2026): `https://arxiv.org/abs/2606.09999`
- Cosmic Threads white paper (2025): `https://arxiv.org/abs/2509.06886`
- Bayesian IMF of young clusters (2014): `https://arxiv.org/abs/1405.3287`
- SLUG + LEGUS Bayesian IMF (2017): `https://arxiv.org/abs/1705.02980`
- MASSCLEAN Monte Carlo clusters (2013): `https://arxiv.org/abs/1311.5264`
- Oey & Clarke (2005): `https://arxiv.org/abs/astro-ph/0501135`
- `pyIGIMF` code: `https://github.com/egjergo/pyIGIMF`
- `galIMF` code paper: `https://arxiv.org/abs/1707.04260`

**Added 2026-11-10 (ADS pass):**

- Shen, Liu, Zheng, Wang, Pang & Zhang (2026), membership selection functions for young open clusters: `https://arxiv.org/abs/2610.25200`
- Hunt (2025), completeness of the open cluster census towards the anticentre: A&A 699, A273
- Cantat-Gaudin (2024), selection function of cluster catalogues: EAS proceedings

**Verified bibcodes (ADS):**

| Reference | Bibcode |
|---|---|
| Weidner, Kroupa & Pflamm-Altenburg (2013) | `2013MNRAS.434...84W` |
| Maschberger & Clarke (2008) | `2008MNRAS.391..711M` |
| Weidner et al. (2014) | `2014MNRAS.441.3348W` |
| Yan, Jerabkova & Kroupa (2022) | `2023A&A...670A.151Y` |
| Jung et al. (2023) | `2023ApJ...954..136J` |
| Grudić et al. (2023) | `2023OJAp....6E..48G` |
| Zinnkann et al. (2026) | `2026A&A...709A...4Z` |
| Zhou, Dib & Kroupa (2026) | `2026MNRAS.547ag504Z` |
| Gjergo et al. (2026) | `2026RAA....26e5012G` |
| Li et al. (2026) | `2026ApJ..1005L..24L` |

**Note:** arXiv HTML tables were accessed via `ar5iv.labs.arxiv.org`. The original VizieR lookup used the wrong identifier (`J/MNRAS/436/3305`); Weidner+2013 is MNRAS **434**, 84, so the correct catalogue ID would be `J/MNRAS/434/84`. Untested — the arXiv source remains the reliable data route.

**Note (2026-11-10):** the arXiv API's `abs:"..."` phrase syntax behaves partly as a disjunction, so hit counts overstate relevance. Record counts for reproducibility, not precision.

**Note (2026-11-10, ADS):** the NASA ADS full-text and citation pass is **complete** (token in `.env` as `ADS_TOKEN`). Beware that `full:"mmax"` alone is unusable — "mmax" also denotes the maximum mass of a neutron star and returns ~3,000 records. Use the hyphenated phrase `full:"mmax-Mecl"` (27 records) or combine with `abs:"cluster"`. See `2-gate1-novelty-memo.md` §2 and §4.1.
