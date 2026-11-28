# Condensed Working Context

*Compiled 2026-11-18. Supersedes `1`–`3` for routine prompting; read those only for full detail.*
*AUTHOR: uploads name/SID/title in both deliverables. Personal profile: CS + maths final-year; strong stats/Monte Carlo; astronomy beginner.*
*This doc is summarized from `doc/old-contexts`.*

---

## 1. Project

**Course:** PHYS1002 AI-assisted research essay. Deliverables: (1) a research paper written to a target journal's standards, (2) a research note (sections A problem/contribution, B journal/length, C AI tools + actual prompts, D ≥2 substantive revisions). Marks: reasoning/evidence 7, lit review 5, originality 5, collaboration 3, question 2, presentation 2, conclusion 1.

**Question (current):** Which generative model best describes the \(m_{\max}\)–\(M_{\rm ecl}\) data — and, given that the published rejection of random sampling is confined to \(M_{\rm ecl} > 10^3\,M_\odot\) where \(M_{\rm ecl}\) is itself IMF-extrapolated, how much of that high-mass deficit survives once selection and that circularity are modelled explicitly?

**Contribution framing (novelty established, Gate 1 PASS):**
1. First hierarchical Bayesian treatment of \(m_{\max}\)–\(M_{\rm ecl}\) — posterior over \((M_{\rm up}, \alpha, \sigma_{\rm int})\), Bayes factors between sampling schemes.
2. First **cluster-inclusion** selection model (not membership-level) for an \(m_{\max}\) compilation.
3. An **identifiability map**, not a verdict. Bayes factor ≈ 1 is a publishable finding.

Claim limits that must be stated in the abstract: not first to compare sampling models (Zinnkann+2026 does binned \(\chi^2\)); not first to model selection (Shen+2026 models *membership*, this models *which clusters were published*); not first to fit the IMF hierarchically (`2606.05762`).

**Status (2026-11-24):** data + test done; **Gate 1 PASS**; **Gate 3 PASS** — selection ruled out, quantitatively and directionally (see §2); **Gate 4 PASS** — the \(M_{\rm ecl}\) circularity accounts for at most ~22% of the deficit (4% if the estimator is isolated from the mass-error model) and the corrected test still rejects at \(p=3\times10^{-4}\) (see `contexts/2-gate4-circularity.md`). Both selection-adjacent explanations are now excluded; the remaining live alternatives are IGIMF/optimal sampling (task 3) and dynamical ejection.

**Models:** H0 random+universal IMF · H1 optimal/sorted sampling · H2 random + \(M_{\rm ecl}\)-dependent \(M_{\rm up}\) · H3 random + selection only (key null). Age is a **required** model component (Zhou+2026): restrict to \(\lesssim\)5 Myr or model the drift.

**Gate 5 update (2026-11-26):** H2 leads on the full age-cut W13 catalogue;
H0 and H2 are tied in the high-mass subset, and no model clears the
high-mass deficit threshold. See §4.3 and `contexts/3-gate5-hierarchical.md`.

**Target journal:** *Monthly Notices of the Royal Astronomical Society* (MNRAS), article type **Paper**, as the PHYS1002 writing model. MNRAS published both Weidner et al. (2013), the primary catalogue and direct precedent, and Maschberger & Clarke (2008), the secondary catalogue and contrasting analysis of selection. **Runner-up:** *Astronomy & Astrophysics*, regular paper; Zinnkann et al. (2026) is a close scientific comparator using different observables.

**Draft length:** aim for **~4,000 words of main text** (3,500–4,500; Introduction through Conclusions, excluding abstract, captions, tables, references and appendices). The [MNRAS author instructions](https://academic.oup.com/mnras/pages/general_instructions) ask for concision and set no page limit for Papers; the condensed course brief specifies no word cap. Keep the selection and IMF-dependent mass-estimation checks and the comparison of overall fit versus high-mass predictive adequacy in the main text. Move extended derivations and sensitivity checks to appendices. Use the `mnras` LaTeX class, a single-paragraph abstract of up to 250 words as the working limit, 1–6 journal keywords, numbered sections, author–year references, and a Data availability statement. See the [selection plan](../doc/journal-selection-plan.md) for the section budget and draft wording for note §B.

---

## 2. Established results (reusable, do not re-derive)

**Data.** Both catalogues parsed from arXiv LaTeX source, fully traceable to table cells.
- Weidner, Kroupa & Pflamm-Altenburg 2013, Table 4 (`arXiv:1306.1229`): 139 → **127 clusters**.
- Maschberger & Clarke 2008, App. B (`arXiv:0808.4089`): 86 → **77 clusters**.
- Exclusion rules are mechanical: nested apertures → keep largest \(M_{\rm ecl}\) (removes 12); repeated measurements → keep most complete \(n\) (removes 9); 24 cross-matches via name normalisation + 6 aliases.
- 61 clusters carry W13's `low_error` flag; 110 have \(M_{\rm ecl} > 50\,M_\odot\).

**IMF conventions** (correctness = continuity at breaks, *not* per-segment renormalisation):

| variant | slopes | range | \(\langle m\rangle\) | \(N(10^3)\) |
|---|---|---|---|---|
| `kroupa2001` | 0.3, 1.3, 2.30 | 0.01–150 | 0.3838 | 2606 |
| **`kroupa2002` (primary)** | 0.3, 1.3, 2.35 | 0.01–150 | 0.3601 | 2777 |
| `kroupa2002_m0.1` | 1.3, 2.35 | 0.10–150 | 0.6113 | 1636 |
| `salpeter` | 2.35 | 0.10–150 | 0.3559 | 2810 |

Validation anchors reproduced from W13 simultaneously: \(\langle m\rangle_{0.1\text{–}150}=0.6113\), \(N(10^3)=1636\), \(m_{\max}\) quantiles at \(10^3\) = 25.8 / 47.1 / 89.9.

**Test.** \(u_i = F(m_{\max,i}\mid M_{{\rm ecl},i})\); under H0 the \(u_i\) are iid U(0,1) → KS test. \(F\) from \(5\times10^5\) MC clusters, \(N\) drawn from \(\xi(N)\propto N^{-2}\), \(N\in[10,10^6]\), Gaussian kernel in \(\log M\) with bandwidth **0.249 dex** (median fractional mass error, 77%). Binning-free and error-aware — the improvement on both comparators.

**Headline numbers.** Random sampling rejected for all 4 conventions × 5 bandwidths × 2 subsamples (28 tests), all \(p<10^{-3}\), spanning \(9\times10^{-4}\) to \(6\times10^{-20}\), always with observed \(m_{\max}\) **below** prediction.

**Localisation (the paper's core).** Below \(100\,M_\odot\) data are consistent with random sampling (ratio ≈ 1.0). The verdict is carried by the **55 clusters above \(10^3\,M_\odot\)**: median \(u = 0.08\), 69% below the 1/6 quantile, observed/predicted median \(m_{\max}=0.46\) (factor 2.2 ≈ 0.34 dex). Full IMF-convention range closes only ~0.17 dex of that.

**Circularity.** At those masses \(M_{\rm ecl}\) is not measured but extrapolated from star counts assuming a canonical IMF — the test is not independent of its hypothesis exactly where it rejects.

**Inter-catalogue systematic.** Over the 24 shared clusters: \(m_{\max}\) ratio M&C/W13 = 1.43 (median abs diff 0.16 dex), \(M_{\rm ecl}\) ratio 0.58. Computed from tabulated values only; comparable to the signal.

**Gate 3 — selection ruled out (memo: `contexts/1-gate3-selection-model.md`).** Two facts need no fit. (i) The test conditions on \(M_{\rm ecl}\), so selection on covariates alone, \(P_{\rm sel}(M_{\rm ecl},t,d)\), cancels between numerator and normalisation and gives \(\Delta\equiv{\rm median}(u\mid M_{\rm ecl}>10^3)=0.5\) exactly, for any coefficients. (ii) A detection threshold has \(a_m>0\), which truncates the low-\(m_{\max}\) tail and **raises** \(\Delta\) (grid: \(a_m=+1\to0.615\), \(+3\to0.705\)); only \(a_m<0\) lowers it (\(-1\to0.39\), \(-3\to0.27\)).
- *Prior-predictive bound (no data).* Over the pre-registered prior, restricted to selection functions that are monotone thresholds at every observed cluster, the 5th percentile of \(\Delta\) is **0.50** for M1 and M2 at all \(\tau\); \(P(\Delta\le0.081)=0.000\). M3 (age+distance) has monotone prior mass \(2.5\times10^{-6}\).
- *Signs alone are not enough.* 100% of the sign-only prior draws that reach 0.081 do so with an **inverted** slope somewhere (`frac_explaining_with_inverted_slope = 1.0`). Restricting to monotone thresholds is what turns an "absorbable" deficit into a refuted one.
- *Posterior.* \(a_m<0\) in every model and every \(\tau\), no posterior mass above zero: \(-3.21\,[-3.60,-2.85]\) (M1, \(\tau=1\)), \(P(a_m>0)<3\times10^{-5}\).
- *Evidence.* Symmetric-prior BF is \(1.6\times10^{17}\)–\(9.4\times10^{22}\) (a statement about needing *some* \(m_{\max}\) dependence, not about selection); sign-only prior \(4.9\times10^{-2}\) to \(1.6\times10^{15}\); **monotone threshold \(0.049\) down to \(3.3\times10^{-5}\)**. The gap between the last two columns is the inversion.
- *Independent diagnostics.* Partial \(\rho\) of \(u\): \(M_{\rm ecl}\) \(-0.48\,[-0.61,-0.32]\), age \(-0.16\) (n.s.), distance **\(+0.24\,[+0.07,+0.40]\)** — the wrong sign for a flux limit. M&C median \(u=0.877\) (\(p=2\times10^{-19}\)) is a **low-mass** effect (0.96 below \(10\,M_\odot\), 0.49 at 100–1000, one cluster above \(10^3\)); it cannot test the high-mass deficit and is not independent support for it.
- *Calibration.* Under H0 the estimator is biased: 20 null catalogues give \(a_m\) 5/50/95 = \(-0.71/-0.35/+0.25\); the real value is 0/20 at or below (null min \(-1.27\)). Power confirmed: \(a_m=+1.5\) recovered 1.41–1.63 with BF \(10^{16}\)–\(10^{23}\). True anti-selection is attenuated (magnitude is a lower bound).
- *Predictive check.* The fitted model matches the \(>10^3\) bin but **over-corrects at \(100\)–\(10^{3}\,M_\odot\)** (0.354 observed vs 0.24–0.25 predicted), i.e. exactly where random sampling works.
- *Robustness.* \(a_m\) unchanged across \(\xi(M)\in\{M^{-2},\text{flat},\text{empirical}\}\): \(-2.56/-2.61/-2.59\).
- *What it licenses.* Selection does **not** explain the median deficit at \(M_{\rm ecl}>10^3\). But Gate 3 does not identify the cause: IGIMF/optimal sampling (Zinnkann+2026), dynamical ejection (Banerjee & Kroupa 2012) and the \(M_{\rm ecl}\) circularity (Cerviño+2013) all predict the same sign, and a selection threshold could still compress the *dispersion* (Yan+2022). So the honest claim is "selection cannot produce the median deficit", and the circularity is the only selection-adjacent explanation left — not the only explanation.

---

## 3. Artifacts (what exists)

```
contexts/      (this file) · 1-gate3-selection-model.md · 2-gate4-circularity.md
doc/           gate3-preregistration.md · gate4-preregistration.md (+ §9 amendments)
data/          weidner2013_table4.csv (139 raw) · maschberger_clarke2008_appB.csv (86)
               unified_clusters.csv (127+77, flags, 24 matches) · duplicates_resolved.csv
               raw/{1306.1229,0808.4089}/ (arXiv LaTeX sources) · README.md
coding/        README.md (gate map + run order) · _paths.py (sys.path bootstrap)
               core/  imf · pit_core (shared MC/kernel machinery)
               gate2/ extract_tables → build_dataset → baseline → pit_test
                      · fig_baseline
               gate3/ selection · gate3_{feasibility,fit,evidence_threshold,
                      diagnostics,ppcheck,recovery,xi} · fig_selection
               gate4/ counts · estimator · gate4_{cloud,pit,recovery}
                      · fig_circularity
results/       README.md (layout + regenerate order)
               gate2/ pit_{summary,robustness,weidner2013}.csv ·
                      random_sampling_baseline.csv
               gate3/ selection_{feasibility,bf,posterior,evidence_threshold,
                      trends,recovery,ppcheck,xi}.csv ·
                      selection_{prior_draws,chain,null_am}.npz
               gate4/ counts_parsed · estimator_validation · pit_circularity ·
                      pit_per_cluster · delta_null · recovery.csv ·
                      recovery_null.npz
               cache/ rs_cloud_<imf>.npz · rs_counts_<imf>.npz (regenerable)
               archive/ pitgrid_*.npz (superseded) · rs_cloud_fresh_*.npz
               regression_anchor/ (frozen outputs + SHA256SUMS; canonical is results/)
figures/       fig1_baseline · fig2_pit · fig3_calibration · fig4_selection ·
               fig5_circularity (pdf+png) · validation/weidner2013_fig1_panelA.png
 latex/paper/   main.tex · references.bib · main.pdf · supporting-materials.zip
 latex/notes/   research-notes.tex · research-notes.pdf
```

Run order and timings for Gate 3 are in `contexts/1-gate3-selection-model.md` §7
(`gate3_fit.py` ≈14 min; total ≈27 min).

---

## 4. Remaining tasks

**Science**
1. ~~**Gate 3 — the selection model.**~~ **Done.** Under the tested model,
   selection on the conditioned covariates cancels, and an inclusion threshold
   favouring higher \(m_{\max}\) cannot move \(\Delta\) below 0.50 (prior;
   BF \(\le0.05\) for the monotone model). Reproducing the deficit requires an
   inverted selection slope somewhere. This rules out the tested threshold as
   an explanation for the median deficit. See `contexts/1-gate3-selection-model.md`.
2. ~~**Quantify the circularity — the blocking item.**~~ **Done; it cannot
   explain the deficit.** Rebuilt \(M_{\rm ecl}\) from the W13 census for every
   cluster that has one (104 of 114 recovered within 0.15 dex; 104 estimator /
   23 literature), applied the same estimator to the simulated clusters, and
   re-ran the PIT conditioning on the inferred mass. The median rises from
   \(\Delta=0.079\) to \(0.171\) (\(f_{\rm explained}=0.22\); \(0.098\) / \(0.04\)
   if the estimator is isolated from the per-cluster mass-error model), against
   a preregistered adequacy threshold of 0.434. The correction raises
   \(\Delta\), so the deficit \(0.5-\Delta\) shrinks but persists; the corrected
   test still rejects uniformity (\(p=3\times10^{-4}\)). See
   `contexts/2-gate4-circularity.md`. Dynamical ejection remains untested.
3. ~~**Hierarchical Bayesian H0–H3 with age.**~~ **Done; the model ranking depends
   on the mass range.** In 120 W13 clusters aged \(\le5\) Myr, H2 (a mass-dependent
   upper IMF limit) has BF \(1.36\times10^5\) vs H0, and H1 has BF 23.4. Above
   \(10^3\,M_\odot\), H2 and H0 are effectively tied (BF 1.19), and H1 is
   disfavoured (BF 0.035). No model reaches the preregistered high-mass PIT
    median of 0.434. H2's overall advantage comes mainly from lower-mass
    clusters. The tested age drift does not change the high-mass conclusion
    (H0-age has BF 2.49 vs H0 on all 125 eligible W13 clusters). See
   `contexts/3-gate5-hierarchical.md` for posteriors, pointwise LOO/WAIC, recovery,
   and catalogue and mass splits. M&C is a robustness check; there is no LEGUS
   fit, and H3 was carried forward from Gate 3.
4. **Injection–recovery**: **partly done** — Gate 3 step 6 verified the
   selection pipeline (power, calibration, attenuation). Gate 5 checks MAP
   recovery for \((M_{\rm up},\alpha)\) under the W13 design. Posterior interval
   coverage and Bayes-factor calibration were outside that recovery run.
5. ~~**Age.**~~ **Done for Gate 5:** primary cut at 5 Myr, with a separate
   log-age drift fit on all 125 eligible W13 clusters.
6. **LEGUS decision**: optional consistency check only. Jung and Zinnkann
   compare integrated \(L_{\mathrm{H}\alpha}/M_{\rm cl}\) at photometric cluster
   mass. These observables need their own forward model and should not be
   pooled with the W13 stellar maxima.

**Documentation debt**

7. ~~**Reference ledger.**~~ **Done** for all 26 bibliography entries. The
   [CSV](../doc/reference-ledger.csv) records ADS bibcodes, verified DOIs and
   claim status for the qualified findings in the bibliography. For Clarke &
   Maschberger it uses the 2011 proceedings bibcode with the 2010 arXiv DOI;
   Shen et al. is listed as a preprint.
8. ~~**Full-text verification.**~~ **Done** for 26 priority and claim-bearing
   papers, including Andrews et al. (2013). See the
   [annotated bibliography](../doc/annotated-bibliography.md),
   [claim audit](../doc/literature-claim-audit.md), and
   [completed plan](../doc/plans/full-text-verification-plan.md).
   Draft from the audit: the strongest deficit above \(10^3\,M_\odot\) is a
   result of our reanalysis; earlier work also found intermediate-mass
   departures. Zinnkann et al. find better relative agreement for optimal
   sampling in LEGUS (nominal \(p\sim10^{-4}\) even for optimal sampling,
   from the accepted arXiv text). Prior work already used conditional
   percentiles, addressed selection with a completeness cut, and identified
   the IMF-dependent mass-estimation problem. Frame novelty around the
   specific W13 tests and the distinction between overall fit and high-mass
   predictive adequacy.

**Writing**

9. ~~**Choose target journal + article type.**~~ **Done:** MNRAS — Paper. Note §B explains the choice and compares the proposed ~4,000 main-text words with the final count of 4,039. See the [journal-selection plan](../doc/journal-selection-plan.md).
10. ~~**Draft and revise the paper.**~~ **Done.** The MNRAS manuscript and
    compiled PDF are in [`latex/paper/`](../latex/paper/). The draft follows the
    claim audit on historical framing, originality, and the scope of the
    selection result.
11. ~~**Draft and compile the research note.**~~ **Done.** See the
    [LaTeX source](../latex/notes/research-notes.tex) and
    [compiled PDF](../latex/notes/research-notes.pdf). Sections A–D run to
    about 1,730 words over three pages. Section D covers three iterations:
    questioning the apparent challenge to a published result, which exposed
    the IMF bug and prompted a full rerun; narrowing the selection claim after
    checking the catalogue comparison; and correcting the paper's claims
    against the full-text literature. The six-page appendix contains 53 entries
    from the [AI session summaries](../doc/ai-log-summaries) and labels early
    requests preserved only in paraphrase.
12. **TODO — GitHub link for supporting evidence (end of project).** Keep
    `latex/paper/supporting-materials.zip` and the current Data availability statement
    for now. Once the GitHub link is ready and accessible to the marker, update
    Data availability in `latex/paper/main.tex` to point to it and rebuild the paper.

---

## 5. Citation shortlist to keep straight

| Work | Role |
|---|---|
| Zinnkann+2026, A&A 709 A4, `2603.24697` | closest comparator; binned \(\chi^2\), optimal sampling, no likelihood/selection/Galactic data |
| Weidner+2014, MNRAS 441 3348, `1404.1075` | quotes the "high degree of degeneracy" — the opening, conceded by the opposing camp |
| Weidner+2013, MNRAS 434 84, `1306.1229` | primary data; dispersion test; Fig. 1 quantiles |
| Maschberger & Clarke 2008, MNRAS 391 711, `0808.4089` | cross-check data; selection-artefact objection, never answered (7 citations since 2020) |
| Cerviño+2013, `1303.7237` | \(m_{\max}\) is a random variable; neither \(N\) nor \(M_{\rm ecl}\) scales the IMF — anchors definitions |
| Yan, Jerabkova & Kroupa 2022/2023, A&A 670 A151 | strongest pro-IGIMF argument; tautness of scatter |
| Shen+2026, `2610.25200` | nearest selection-model precedent (membership level) |
| Hunt+2026, `2510.18343` | transferable logistic selection function (Gaia open clusters) |
| Zhou, Dib & Kroupa 2026, `2603.11782` | age evolution → age is mandatory in the model |
| Grudić+2023, `2307.00052` | stochastic camp from simulations; stacked IMF truncates ~28 \(M_\odot\) |
| `2606.05762` | closest methodological precedent: Bayesian MF forward model, 163 open clusters, low-mass slope |

SciPy/numpy/pandas stack; fixed seeds; keep `pit_core.py` as the single shared engine so figures and posteriors agree.
