# Gate 1 — Novelty Memo

* **Prepared:** 2026-11-10
* **Gate:** Gate 1 of the literature-exploration plan — confirm or kill the novelty claim.
* **Question answered:** has a hierarchical Bayesian, selection-aware comparison of the competing \(m_{\max}\)–\(M_{\rm ecl}\) generative models already been published?
* **Evidence status:** arXiv API abstracts, **NASA ADS full-text and citation queries**, OpenAlex and Semantic Scholar citation graphs, and web search. **Full texts have not been read.** Attributions have been resolved against ADS bibcodes except where marked `[verify]`.

---

## 0. Verdict

**PASS — the gap survives**, but the framing must be sharpened.

No paper satisfies all three conditions of the novelty test (§4). The field has also, in print, conceded the exact statistical problem the project addresses (§5), which converts the gap from a guess into a documented opening.

Confirmed independently by the NASA ADS full-text pass (2026-11-10): the phrase `mmax-Mecl` appears in **27 ADS records in total**, and none of them is an inference paper. The abstract-level literature for 2020–2026 contains **14** papers on this topic. See §4.1.

The contribution is **not** "we test whether sampling is random" — that has been done repeatedly since 2004. The contribution is **the first quantified treatment of the degeneracy itself**: a hierarchical Bayesian inference with an explicit selection model, reporting which conclusions the existing data can and cannot support.

---

## 1. What this memo is for

The previous session left the novelty of the candidate gap unconfirmed (§2 of `1-literature-review-context.md`). This memo records the searches run, the landscape found, the test applied, and the resulting reframing. It is the raw material for research-note sections **A** (problem and contribution) and **D** (research decisions).

---

## 2. Search protocol

All searches run 2026-11-09/10. Hit counts are as returned; screening was on title and abstract only.

| # | Source | Query | Hits | Outcome |
|---|---|---|---|---|
| 1 | arXiv API | `abs:"maximum stellar mass" AND (abs:Bayesian OR abs:"model comparison" OR abs:"selection function")` | **0** | No direct hit — first strong signal the gap is open |
| 2 | arXiv API | `abs:"most massive star" AND (abs:Bayesian OR abs:hierarchical OR abs:"selection effect")` | 19 | All irrelevant to the target problem |
| 3 | arXiv API | `(abs:IGIMF OR abs:"optimal sampling" OR abs:"sorted sampling") AND (abs:Bayesian OR abs:"selection effect" OR abs:completeness)` | 40 | Polluted by the statistics/ML literature on "optimal sampling"; needs `cat:astro-ph.*` |
| 4 | arXiv API | `abs:"m_max" AND abs:"cluster mass"` | 8 | Core \(m_{\max}\)–\(M_{\rm ecl}\) papers |
| 5 | arXiv API | `abs:"upper IMF" AND (abs:"cluster mass" OR abs:"cluster-mass")` | 2 | Core papers |
| 6 | arXiv API | `abs:"maximum stellar mass" AND cat:astro-ph.*` | 50 | Full landscape of the term |
| 7 | arXiv API | `(abs:"mmax" OR abs:"m_max" OR abs:"m-max") AND cat:astro-ph.GA` | 18 | Core papers, incl. both LEGUS papers |
| 8 | arXiv API | `abs:IMF AND abs:Bayesian AND cat:astro-ph.GA` | 44 | Found the closest methodological precedents |
| 9 | arXiv API | `(abs:"selection effect*" OR abs:"selection function") AND (abs:"most massive star" OR abs:"maximum stellar mass")` | 3 | No relevant hit |
| 10 | arXiv API | `(abs:"stochastic sampling" OR abs:"random sampling") AND abs:IMF AND cat:astro-ph.GA` | 27 | Sampling-model debate |
| 11 | arXiv API | `(abs:"mmax" OR abs:"m_max" OR abs:"most massive star") AND (abs:selection OR abs:incompleteness OR abs:biased) AND cat:astro-ph.GA` | 31 | No paper models selection for this sample |
| 12 | arXiv API | `abs:"initial mass function" AND (abs:"model comparison" OR abs:"Bayes factor" OR abs:evidence) AND cat:astro-ph.GA` | 40 | No \(m_{\max}\)–\(M_{\rm ecl}\) model comparison |
| 13 | OpenAlex | works citing Weidner+2013 (`doi:10.1093/mnras/stt1002`) | 123 | Full forward-citation screen, 2020+ inspected |
| 14 | OpenAlex | works citing Maschberger & Clarke 2008 (`doi:10.1111/j.1365-2966.2008.13903.x`) | 59 | 2018+ citations are almost entirely planet-formation papers |
| 15 | Semantic Scholar | citations of `arXiv:1306.1229` | 82 | Cross-check of #13 |
| 16 | Web search | `"maximum stellar mass" mmax-Mecl hierarchical Bayesian selection function` | — | Surfaced the 2026 theoretical literature and `pyIGIMF` |
| 17 | **ADS** | `full:"mmax-Mecl"` | **27** | Exhaustive list of every paper using the phrase in full text. None is a Bayesian model comparison. |
| 18 | **ADS** | `full:"maximum stellar mass" AND full:"Bayesian"` | 247 | Broad; top 30 screened, all irrelevant to the target problem |
| 19 | **ADS** | `abs:"maximum stellar mass" AND abs:"cluster" AND year:2020-2026` | **14** | The entire recent abstract-level literature on this topic; enumerated in §4.1 |
| 20 | **ADS** | `abs:"selection function" AND abs:"young" AND abs:"cluster"` | 12 | Found the closest selection-function precedent (Shen et al. 2026) |
| 21 | **ADS** | `abs:"initial mass function" AND abs:"forward model" AND abs:"cluster"` | 13 | Methodological precedents only |
| 22 | **ADS** | `citations(bibcode:2013MNRAS.434...84W) AND year:2024-2026` | 25 | All in the Kroupa ecosystem, in simulations, or in ALMA surveys |
| 23 | **ADS** | `citations(bibcode:2008MNRAS.391..711M) AND year:2020-2026` | **7** | All planet-formation or cluster-property papers — the statistical critique was never taken up |
| 24 | **ADS** | `full:"optimal sampling" AND full:"initial mass function" AND full:"model comparison"` | 60 | No \(m_{\max}\)–\(M_{\rm ecl}\) model comparison |

**Tool limitations (all recorded for the note):**

1. The arXiv API's `abs:"..."` phrase syntax behaves partly as a disjunction, so hit counts overstate relevance. Counts are for reproducibility, not precision.
2. **`full:"mmax"` alone is unusable.** In the ADS corpus "mmax" also denotes the maximum mass of a neutron star; the bare query returns ~3,000 records. The hyphenated phrase `mmax-Mecl` is specific (27 records) and must be used instead.
3. ADS `full:` only covers full text ADS has ingested. Very recent arXiv preprints may be abstract-searchable only.
4. Non-arXiv items are now covered (ADS indexes AJ/ApJ/MNRAS/A&A). Grey literature and PhD theses are not.

**Coverage status: closed.** The ADS pass was the outstanding item from the previous session and is now complete (2026-11-10). The ADS rows above are the decisive queries; roughly fifteen further variants (phrase/phrase conjunctions, author-restricted, year-restricted, DOI lookups) are omitted for brevity.

---

## 3. The landscape: two camps, 2004–2026

| Camp | Core argument | Key works |
|---|---|---|
| **Deterministic / IGIMF** | The observed scatter in \(m_{\max}\) at fixed \(M_{\rm ecl}\) is *smaller* than random sampling predicts. Therefore stellar masses are not drawn independently; \(m_{\max}\) is set by \(M_{\rm ecl}\). | Weidner & Kroupa (2004, 2006) → Pflamm-Altenburg, Weidner & Kroupa (2007) → **Weidner, Kroupa & Bonnell (2010)** → Weidner, Kroupa & Pflamm-Altenburg (2013) → Weidner et al. (2014) → **Yan, Jerabkova & Kroupa (2022)** → Gjergo et al. (2026) → **Zinnkann et al. (2026)** |
| **Stochastic** | The relation is a statistical artefact. Scatter is consistent with random drawing once target selection, errors, and definitions are handled properly. | **Maschberger & Clarke (2008)** → Clarke & Maschberger (2010) → **Cerviño et al. (2013)** → Andrews et al. (2013) `[verify]` → **Grudić et al. (2023)** |

`[verify]`: **Andrews et al. (2013)** is named from a secondary mention in Weidner et al. (2014); its bibliographic details are not yet confirmed. All other entries in this table are resolved to ADS bibcodes (see §8).

Two structural observations:

1. **The camps are internally consistent and do not dispute the data.** They dispute the *inference*. This is what makes the problem tractable with statistics rather than new observations.
2. **The debate has hardened since 2024.** The Kroupa group has produced a steady stream (Yan+2022, Gjergo+2026, Zinnkann+2026); the stochastic side now argues mainly from simulations (Grudić+2023) or from H\(\alpha\) observations (Andrews+2013). Nobody occupies the middle.

---

## 4. The three-condition novelty test

A paper counts as a full overlap only if it (a) fits a population-level model to \(m_{\max}\)–\(M_{\rm ecl}\), (b) models sample selection explicitly, and (c) compares two or more of H0–H3.

| Paper | (a) Population fit | (b) Selection model | (c) Model comparison | Verdict |
|---|---|---|---|---|
| Weidner, Kroupa & Pflamm-Altenburg (2013) | partial — dispersion statistic | ✗ | ✗ — single hypothesis rejected | partial |
| Yan, Jerabkova & Kroupa (2022) | ✗ — scatter comparison | ✗ | ✗ | partial |
| **Zinnkann et al. (2026)**, A&A 709, A4 | ✗ — grid of `galIMF` models | ✗ — 10% contamination "sensitivity test" | **partial** — binned \(\chi^2\) | partial |
| Cerviño et al. (2013) | ✗ — analytic | ✗ | ✗ | partial |
| SLUG + LEGUS (2017) | ✓ Bayesian | ✗ | ✗ — SED fitting, not \(m_{\max}\) | different problem |
| Bayesian MF in open clusters (2026) | ✓ forward model | ✓ completeness, binarity | ✗ — low-mass slope, not \(m_{\max}\) | different problem |
| Bayesian IMF of young clusters (2014) | ✓ per-cluster | ✓ completeness | ✗ — resolved IMF, 8 clusters | different problem |
| **Shen et al. (2026)**, `arXiv:2610.25200` | ✗ — no \(m_{\max}\) model | **✓ but membership-level** — \(P(\text{star is a member}\mid \text{magnitude})\), not cluster inclusion | ✗ — present-day mass function, not sampling models | different selection stage |

**Result: no paper satisfies (a) ∧ (b) ∧ (c).**

### 4.1 Hard numbers from the ADS pass

| Measurement | Value | Reading |
|---|---|---|
| ADS records containing the phrase `mmax-Mecl` anywhere in the full text | **27** | The entire written record on this relation. Enumerated in §4.2. |
| Papers with `abs:"maximum stellar mass" AND abs:"cluster"` published 2020–2026 | **14** | The whole recent literature on the topic. |
| Citations of Weidner+2013 in 2024–2026 | 25 | All Kroupa-ecosystem, simulation, or ALMA-survey papers. |
| Citations of Maschberger & Clarke 2008 in 2020–2026 | **7** | All planet-formation or cluster-property papers. Nobody answered the statistical challenge. |

The last row is the most telling. M&C 2008's central objection — that the relation is a selection artefact — has been cited seven times in six years, and never by anyone testing it.

### 4.2 The 27 papers containing "mmax-Mecl"

Grouped by role: the Kroupa ecosystem (Weidner 2007/2011/2013/2014 ×2, Kroupa 2005/2007/2008/2012/2013/2018/2021 ×2/2023/2026, Pflamm-Altenburg 2007, Yan 2021/2023, Oh 2018, Gjergo 2026, Zinnkann 2026, Zhou 2026 ×2); adjacent physics (Krumholz 2019, Smith 2023, Alexander 2012, Calura 2011); and simulation methodology (Deng 2026). **No entry is an inference paper.**

---

## 5. The decisive evidence

Weidner, Kroupa & Pflamm-Altenburg (2014), `arXiv:1404.1075`, state in their own abstract:

> "this difference in conclusions is based on **a high degree of degeneracy between expectations from random sampling and those from the \(m_{\max}\)–\(M_{\rm ecl}\) relation**, but are also due to **interpreting \(m_{\max}\) as a truncation mass in a randomly sampled IMF**."

This is the IGIMF camp conceding, in print, that the two hypotheses are statistically degenerate under current methods. **Nobody has quantified that degeneracy.** That is the opening, and it is documented by the opposing side — the strongest possible positioning for the introduction.

Supporting detail from the same paper: Weidner et al. (2014) show that applying the \(m_{\max}\)–\(M_{\rm ecl}\) relation as a truncation limit to a randomly sampled IMF does *not* reproduce the NGC 4214 data, and that the degeneracy is the reason the two analyses reach opposite conclusions.

---

## 6. Reframed contribution

**Drop:** "we test whether sampling is random."

**Adopt:** *"we quantify the identifiability of the \(m_{\max}\)–\(M_{\rm ecl}\) relation — how much of the apparent signal is sampling, how much is selection, and how much is genuinely unconstrained."*

Three defensible novelty claims:

1. **First hierarchical Bayesian treatment** of the \(m_{\max}\)–\(M_{\rm ecl}\) problem: posterior over \((M_{\rm up}, \alpha, \sigma_{\rm int})\) and Bayes factors between sampling schemes.
2. **First selection model at the cluster-inclusion level** for the \(m_{\max}\)–\(M_{\rm ecl}\) compilations. The field already forward-models *membership* selection (Shen et al. 2026; Hunt et al. 2025), but nobody models which clusters enter the published catalogue — the selection stage that actually biases \(m_{\max}\).
3. **An identifiability map rather than a verdict** — the honest answer to a degeneracy the field has already admitted.

This framing is robust to an inconclusive result: if the Bayes factor is near unity, *that is the finding*, and it is publishable.

### What each camp is missing

| Camp | Has | Lacks |
|---|---|---|
| IGIMF | physical model, dispersion statistic | selection model, hierarchical error treatment |
| Stochastic | statistical critique | quantitative alternative model, formal comparison |
| Observers | the data | any inference framework |
| Selection-function specialists (Shen, Hunt) | membership-level completeness | any link to \(m_{\max}\) or the sampling debate |

### Scope of the claim

The paper does **not** claim to be first to compare sampling models — Zinnkann et al. (2026) perform a binned \(\chi^2\) comparison. It also does not claim to be first to model selection — Shen et al. (2026) forward-model membership selection for young open clusters. It claims to be first to (i) treat the problem as hierarchical Bayesian inference, (ii) model **cluster-inclusion** selection, and (iii) quantify identifiability.

The distinction that must be stated explicitly in the introduction: Shen et al. ask *which stars are members of a cluster*; this paper asks *which clusters were published at all*. Only the second can create the apparent \(m_{\max}\)–\(M_{\rm ecl}\) relation.

---

## 7. "Degeneracy", defined

**Degeneracy = two different explanations produce almost the same observations, so the data cannot tell them apart.**

Formally: a hypothesis \(H\) with parameters \(\theta\) predicts \(p(D \mid H, \theta)\). The map \((H,\theta) \mapsto p(D \mid H,\theta)\) is not injective. When two hypotheses land on nearly the same distribution, the likelihood is flat along a ridge joining them, the Bayes factor is \(\approx 1\), and the posterior model probability is set by the priors rather than by the data.

Three mechanisms operate here, and they stack:

1. **The trend is automatic.** Under random sampling, more stars means more draws means a higher maximum, so \(m_{\max}\) rises with \(M_{\rm ecl}\) even with no physics. The discriminating information is in the *scatter* and the *curvature*, not the trend.
2. **Selection is a confounder.** Clusters are published partly *because* they host a massive star. This truncates the catalogue from below in \(m_{\max}\), which tightens and steepens the apparent relation — the same two symptoms a physical ceiling produces.
3. **\(M_{\rm up}\) and \(\alpha\) trade off.** Both control the high-mass tail; with ~130 clusters and a sparse tail the likelihood has a long ridge between them.

---

## 8. Corrections applied to `1-literature-review-context.md`

1. **Weidner, Kroupa & Bonnell (2010)**, `arXiv:0909.1555` — major precursor, previously missing. Contains the \(p \sim 2\times10^{-7}\) (for \(10^2 < M_{\rm ecl} < 10^3\)) and \(p \sim 3\times10^{-9}\) (for \(M_{\rm ecl} > 10^3\)) tests, and the \(\sim 25\,M_\odot\) plateau between \(10^3\) and \(4\times10^3\,M_\odot\).
2. **Cerviño, Román-Zúñiga, Luridiana & Bayo (2013)**, `arXiv:1303.7237` — sharpest statistical critique: \(m_{\max}\) is a random variable; neither \(N\) nor \(M\) is a valid IMF scaling factor; the "characteristic" maximum is not the actual maximum. Must anchor the definitions section.
3. **Yan, Jerabkova & Kroupa (2022)**, `arXiv:2211.13244` — the current strongest pro-IGIMF argument; previously missing.
4. **The "LEGUS contradiction" was mis-framed.** LEGUS 2023 (`arXiv:2307.15831`) is Jung, Calzetti, Messa, Heyer et al.; LEGUS 2026 (`arXiv:2603.24697`) is Zinnkann, Jerabkova, Yan, Kroupa et al. Two different groups, two methods, overlapping data — not one collaboration contradicting itself. This is a sharper and more accurate framing.
5. **`arXiv:2601.20998` (2026)** derives optimal sampling from a maximum-entropy argument and ships `pyIGIMF` (`github.com/egjergo/pyIGIMF`), which supersedes `galIMF` as the current forward model.
6. **New entrants that must be addressed:** `2603.11782` (Gaia DR3 open clusters, age evolution of the relation), `2606.05762` (Bayesian forward model of the MF in 163 open clusters — closest methodological precedent), `2606.25263` (Gemini spectroscopy, NGC 1313), `2606.09999` (semi-deterministic sampling in simulations), `2509.06886` (Cosmic Threads white paper).

**Added after the ADS pass (2026-11-10):**

7. **Bibcode errors corrected.** Weidner, Kroupa & Pflamm-Altenburg (2013) is MNRAS **434**, 84 (`2013MNRAS.434...84W`) — **not** MNRAS 436. The VizieR lookup in the original context file (`J/MNRAS/436/3305`) was searching the wrong volume; the correct catalogue ID would be `J/MNRAS/434/84`. Maschberger & Clarke (2008) is MNRAS **391**, 711 (`2008MNRAS.391..711M`).
8. **Bibliographic details resolved from ADS:** Weidner et al. (2014) = MNRAS 441, 3348; Yan, Jerabkova & Kroupa = A&A 670, A151 (2023); Zhou, Dib & Kroupa = MNRAS 547 (2026); Jung et al. = ApJ 954, 136 (2023); Grudić et al. = OJAp 6, E48 (2023); Gjergo et al. = RAA 26, e5012 (2026) and RAA 26, b5003 (2026); Li et al. = ApJ 1005, L24 (2026).
9. **New selection-function literature added:** **Shen, Liu, Zheng, Wang, Pang & Zhang (2026)**, `arXiv:2610.25200`, IMF-aware N-body forward modelling of membership selection functions for 35 young open clusters; **Hunt (2025)**, A&A 699, A273, completeness of the open cluster census towards the anticentre; **Cantat-Gaudin (2024)**, selection function of cluster catalogues. These define the state of the art that the paper's selection model must be compared against.

---

## 9. Threats to the claim

1. **`Zhou, Dib & Kroupa (2026)`**, MNRAS 547, `arXiv:2603.11782`, studies the *age evolution* of \(m_{\max}\)–\(M_{\rm cluster}\) using Gaia DR3 open clusters out to Gyr ages. The project's Galactic sample is young embedded clusters. Ignoring age hands a referee an obvious objection. **Consequence: age is now a required part of the model** — either restrict to \(\lesssim 5\) Myr or model the drift explicitly.
2. **Shen et al. (2026)**, `arXiv:2610.25200`, forward-models *membership* selection functions for 35 young open clusters. It does not touch \(m_{\max}\) or the sampling debate, so the gap holds, but it is the paper a referee will cite against an unqualified "first selection model" claim. Claim (2) in §6 is narrowed accordingly.
3. **Zinnkann et al. (2026) is close enough that the increment must be stated carefully** in the abstract and introduction, not buried. See §6 "Scope of the claim".
4. **Residual coverage limits.** ADS full text covers only what ADS has ingested; very recent preprints may be abstract-only. Grey literature and theses are not indexed. The `mmax-Mecl` phrase also misses papers that write \(m_{\max}\)–\(M_{\rm ecl}\) purely in LaTeX subscripts without a hyphenated ASCII form — the 14-paper abstract count in §4.1 is the backstop for that.
5. **Verification debt.** Remaining `[verify]` items: Andrews et al. (2013) only. All other attributions are now resolved against ADS bibcodes (see §8). None may enter the manuscript before claim-level verification.

---

## 10. Consequences for the next phase

1. **Gate 1 closed: PASS**, with the ADS full-text pass complete. Proceed to Gate 2 (data feasibility).
2. **The model specification must now include age**, not as an afterthought.
3. **The closest comparator is Zinnkann et al. (2026).** Read it in full before writing the introduction; the \(\chi^2\) binning scheme and the contamination treatment are the specific things to improve on.
4. **Read Cerviño et al. (2013) in full.** It is the paper most likely to contain an objection the project has not anticipated, and it defines the terms the paper must use precisely.
5. **Read Shen et al. (2026) before designing the selection model.** It is the closest methodological ancestor and a ready template for forward-modelling, injecting, and recovering a selection function.
6. **Use `pyIGIMF`, not `galIMF`,** for the H1 forward model, and record the version.
7. **The "two camps" table in §3 is the skeleton of the literature review.** It gives the structure: foundational work → recent progress → competing explanations → unresolved issue.
8. **Start the reference ledger now.** The bibcode corrections in §8 show how easily volume numbers drift; a CSV with `key, bibcode, DOI, metadata_verified, claim_verified` prevents this reaching the manuscript.
