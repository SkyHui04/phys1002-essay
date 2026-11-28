# Research Note — Gate 1, Gate 2, and the IMF Correction

**Phase:** From committed topic to a validated (and twice-revised) central claim
**Date:** 2026-11-10
**AI tool:** OpenCode (agent harness), model DeepSeek V4.1 Flash Free
**Materials consulted by the AI:** `contexts/*.md`, arXiv API, OpenAlex,
Semantic Scholar, NASA ADS, arXiv LaTeX sources of `1306.1229` and `0808.4089`,
`topic19_ringdown_PRD_paper.pdf`
**New artefacts:** `contexts/2-gate1-novelty-memo.md`,
`contexts/3-gate2-data-and-baseline.md`, `contexts/4-model-specification.md`,
`coding/*.py`, `data/*.csv`, `results/*.csv`, `figures/fig1_baseline.*`,
`figures/fig2_pit.*`

---

## 1. Goal of this phase

Turn the committed topic (the \(m_{\max}\)–\(M_{\rm ecl}\) relation) into a
claim that is (a) genuinely unclaimed in the literature, (b) supported by data
we can actually extract, and (c) checkable by a method the student can defend.

The phase opened with a plan to test whether random sampling is correct. It
ends with that plan abandoned, a published result we tried to overturn turning
out to be correct, and a different and narrower question left standing.

---

## 2. Conversation flow

| Step | What happened | Who drove it |
|---|---|---|
| 1 | Novelty search across arXiv, OpenAlex, Semantic Scholar, ADS (24+ queries); every bibcode verified | AI ran; student required a novelty gate before any coding |
| 2 | First thesis ("test whether sampling is random") found to be already taken → reframed as "quantify identifiability" | Evidence |
| 3 | Data extraction from arXiv LaTeX sources; 139 → 127 clusters, 86 → 77 clusters, 24 cross-matched | AI built; student required traceability to table cells |
| 4 | First baseline + PIT test produced a striking result: \(p=0.19\) vs \(8\times10^{-20}\) depending on IMF | AI |
| 5 | Student asked for layman explanation, revised thesis, and a one-paragraph pitch | Student |
| 6 | Student asked for a full section plan and a complete drafted introduction | Student |
| 7 | Student supplied an exemplar PRD paper and asked for a length/depth/ambition comparison **without** researching its topic | Student |
| 8 | Student asked whether resolving the W13 Fig. 1 discrepancy was costly — this question exposed the bug | Student |
| 9 | IMF implementation found to be wrong; all headline numbers invalid | AI, on inspection |
| 10 | Student ordered a full re-run of the robustness suite rather than a patch | Student |
| 11 | Result: the rejection is robust; the original thesis is dead; a narrower claim survives | Evidence |

The pattern in this phase is the reverse of phase 1. In phase 1 the student kept
asking for more information before deciding. Here the student kept asking
**"how sure are we?"** — and that question, repeated, is what eventually
uncovered a two-gate-old error.

---

## 3. Prompt log (verbatim)

Prompts quoted exactly as issued.

| # | Prompt | Purpose | Effect |
|---|---|---|---|
| 1 | "Please read [PDF 1], which is considered a good sample. Without doing external research on their topic, validate if what we are doing is of similar length, depth, research ambition of the other paper." | Set a calibration target for scope without importing the exemplar's subject matter | AI extracted the PDF, measured 8,139 body words / 7 figures / 4 tables / 26 references, and found our plan at 0.86 of body length but 0.57 of figures and no appendix |
| 2 | "For the Weidner+2013 Fig. 1 vs Table 1 reproduction discrepancy, is it costly to resolve it on our own?" | Test whether an unresolved validation gap was affordable to close | AI read the W13 LaTeX source, found \(\alpha_2=2.35\) with no break at \(1\,M_\odot\), and discovered the IMF implementation was wrong |
| 3 | "re-run the full robustness suite under the corrected IMF to see whether anything else survives" | Refuse a patch; demand the whole result be re-derived | AI rewrote `imf.py`, `pit_test.py`, `fig_baseline.py`, regenerated all outputs, and reported that the central claim did not survive |
| 4 | "Before you do more, make an entry to ai-log-summaries about this session (all works made since topic was finalised). Document how our topics was pivoted multiple times, how I questioned our confidence to challenge the original paper, and where we stand at this point." | Freeze the record before further work | This document |

Earlier in the phase the student also requested, in substance: a layman-level
explanation of what had been done and found; a restated thesis; a
one-paragraph pitch; a full section list with per-paragraph summaries; and a
complete drafted introduction. Those requests produced no persistent artefacts
and are recorded here in paraphrase rather than quotation.

---

## 4. The pivots

The research question changed three times, and its framing once. Only the
framing change was rhetorical; the other three were forced by evidence.

| # | Claim | Trigger | Evidence | Status |
|---|---|---|---|---|
| P0 | "Test whether star formation samples the IMF randomly, using a selection-aware hierarchical Bayesian model." | End of topic selection | Data confirmed to exist | **Dead** — Gate 1 found the direct test already published |
| P1 | "Quantify the *identifiability* of the \(m_{\max}\)–\(M_{\rm ecl}\) relation: how much can the data actually distinguish random from deterministic sampling?" | Gate 1 novelty search | No paper fits a population-level model to \(m_{\max}\)–\(M_{\rm ecl}\) with an explicit selection function and compares \(\ge 2\) sampling hypotheses | **Superseded** — too abstract to be falsifiable |
| P2 | "The published rejection of random sampling is not robust to the choice of IMF variant: \(p=0.19\) under a four-segment Kroupa form vs \(8\times10^{-20}\) under a three-segment form." | First Gate 2 result | PIT test on 127 clusters | **Dead** — the four-segment IMF was built incorrectly |
| P3 | (framing discipline, not a new claim) Avoid "random sampling is correct"; avoid "artefact of the IMF convention"; say "the rejection is sensitive to a modelling choice the papers do not state." | Student's caution about overclaiming | — | **Moot** — the sensitivity does not exist |
| P4 | "The rejection is real and robust, but it is carried entirely by the \(M_{\rm ecl}>10^3\,M_\odot\) clusters, where \(M_{\rm ecl}\) is not measured but IMF-extrapolated — so the test is not independent of the hypothesis it tests." | Full re-run after the bug fix | 28 robustness tests, all \(p<10^{-3}\); mass-binned PIT | **Current, unvalidated** |

**P0 → P1** was the novelty gate doing its job. The honest version of the
original idea had already been done.

**P1 → P2** was data doing its job. An abstract identifiability claim became a
number.

**P2 → P4** was a bug being found. This is the important one.

**P3** is worth recording separately because it was the student's instinct, not
the evidence, that produced it — and it turned out to be right for the wrong
reason. The student wanted a claim hedged enough to survive scrutiny. The
hedging was unnecessary because the underlying result was false.

---

## 5. How confidence was questioned

The student repeatedly pressed on whether we were entitled to contradict a
published paper. Three distinct forms of the question:

1. **"Is our claim too strong?"** → produced P3, the three-tier framing.
2. **"What would it take to be sure?"** → produced the exemplar comparison,
   which showed our validation surface was thinner than a publishable paper's:
   no appendix, half the display items, and one unexplained reproduction
   failure.
3. **"How expensive is it to close that failure?"** → produced the discovery.

The third question is the one that mattered. The reproduction failure had been
logged as an "open issue" in `3-gate2-data-and-baseline.md` §9 and carried
forward as a caveat to be disclosed. It was, in fact, a bug in our own code,
and the caveat would have been a false confession published in an appendix.

The general lesson, and the one worth carrying into the research note: **an
unexplained discrepancy in a reproduction is not a caveat, it is a lead.** The
student's insistence on costing it out — rather than accepting it as a
limitation — is what converted a wrong paper into a correct one.

It is also the clearest instance in this project of the student evaluating the
AI's work rather than accepting it. The AI had twice declared the data
"PASS" while the core numerical machinery was wrong.

---

## 6. What was wrong, precisely

`coding/imf.py` normalised each power-law segment of the IMF by its own number
integral instead of enforcing continuity at the break points. The resulting
mass function had far too few low-mass stars and a mean stellar mass roughly
twice too large:

| IMF | broken \(\langle m\rangle\) | correct \(\langle m\rangle\) |
|---|---|---|
| 3-segment, \(\alpha_2=2.3\) | 0.7874 | 0.3838 |
| 4-segment, \(\alpha=2.7\) above 1 | 0.5705 | 0.2921 |

Because \(N=M_{\rm ecl}/\langle m\rangle\), the predicted \(m_{\max}\) was far
too low, and the observed \(m_{\max}\) therefore looked consistent with random
sampling. The \(p=0.19\) was an artefact of arithmetic, not a property of the
data.

A second, compounding error: the "four-segment Kroupa (2001)" variant with
\(\alpha=2.7\) above \(1\,M_\odot\) is **not a published IMF**. It was
constructed from a misreading. The central lever of the P2 thesis did not exist
in the literature it claimed to survey.

The corrected implementation reproduces all three of Weidner+2013's published
anchors simultaneously:

| quantity | W13 | reproduced |
|---|---|---|
| \(\langle m\rangle\) over 0.1–150 | 0.61 | 0.6113 |
| \(N_{\rm tot}\) at \(10^3\,M_\odot\) | 1636 | 1636 |
| \(m_{\max}\) quantiles at \(10^3\) | 25 / 47 / 89 | 25.8 / 47.1 / 89.9 |

---

## 7. Where we stand

### The result

Random sampling is rejected under every published IMF convention, at every
kernel bandwidth, and in every subsample. **All 28 tests give \(p<10^{-3}\)**;
the \(p\)-value spans sixteen orders of magnitude (from \(9\times10^{-4}\) to
\(6\times10^{-20}\)) but the sign never changes. Weidner+2013 are correct.

The discrepancy is not uniform. Below \(100\,M_\odot\) the data are consistent
with random sampling. Above \(10^3\,M_\odot\) the observed \(m_{\max}\) is a
factor **2.2** below the predicted median, and 69% of those clusters fall below
the 1/6 quantile. **The entire rejection is carried by 55 objects.**

That deficit is 0.34 dex. The full range of published mass-scale conventions
shifts the prediction by only 0.17 dex — half the gap. No IMF convention can
absorb it, which is exactly why the rejection is robust, and exactly why the
surviving question is not about the IMF.

### The surviving question

At \(M_{\rm ecl}>10^3\,M_\odot\), \(M_{\rm ecl}\) is not measured. It is
extrapolated from observed star counts assuming a canonical IMF — and then used
to test that same IMF. The circularity bites hardest precisely where the
rejection comes from. This is P4, and it is **not yet validated**.

### Repository state

| Item | State |
|---|---|
| `contexts/0-project-guidelines.md`, `contexts/0-personal-profile.md` | unchanged |
| `contexts/1-literature-review-context.md` | 381 lines, all bibcodes verified |
| `contexts/2-gate1-novelty-memo.md` | 213 lines, gate PASSED for P1 |
| `contexts/3-gate2-data-and-baseline.md` | rewritten; §1 now records that P2 is dead |
| `contexts/4-model-specification.md` | §4 and §10 rewritten for P4 |
| `coding/imf.py` | rewritten, self-tests against all three W13 anchors |
| `coding/pit_test.py` | rewritten; full variant × bandwidth × subsample grid |
| `coding/fig_baseline.py`, `coding/baseline.py` | updated to the new variants |
| `data/` | unchanged and unaffected by the bug (tabulated values only) |
| `results/`, `figures/` | all regenerated |
| Paper draft | **not started**; the section plan from step 6 is now obsolete |

### Decisions pending

1. **Adopt P4 or re-scope.** P4 is a real question with a decisive test, but it
   is not yet evidence — only a hypothesis about where the discrepancy comes
   from.
2. **The decisive test:** rebuild \(M_{\rm ecl}\) from the observed star counts
   with an independently varied IMF and re-run the PIT. If the high-mass
   deficit shrinks, the circularity is demonstrated. If it survives, P4 dies
   too and the paper needs a third direction.
3. **Presentation plan.** The exemplar comparison recommended 5–7 figures, 3
   tables, and three appendices (derivation, calibration, provenance). That
   advice stands, but the content of every figure changes with P4.

---

## 8. Limitations of this phase

- The bug survived two gates and a written "PASS" verdict. The gate structure
  checked novelty and data availability; it did not check numerical correctness
  against the source paper's own published numbers. That check now exists
  (`python coding/imf.py`) but was added after the fact.
- P4 rests on a mass-binned diagnostic of 127 clusters, of which 55 carry the
  result. It has not been tested against a rebuilt mass scale.
- The inter-catalogue systematic (24 matched clusters, median \(m_{\max}\) ratio
  1.43, 0.16 dex) is established but small-\(n\).
- No paper text exists yet. Three full pivots happened before a single sentence
  of the manuscript was written, which is defensible but has consumed most of
  the available time.
- One earlier claim must be withdrawn from the record: the assertion that
  Maschberger & Clarke's 0.36 \(M_\odot\) is "not consistent with any IMF we can
  construct". It is exactly the correct \(\langle m\rangle\) for a 0.01–150
  Kroupa IMF. They were right and we were wrong.

---

## 9. What this phase demonstrates

1. **Gating before building.** Requiring a novelty check and a data check
   before any modelling killed P0 cheaply, before it cost a draft.
2. **Demanding traceability.** Because every number traces to a table cell in
   an arXiv source, the reproduction failure was localisable at all. A pipeline
   built on scraped HTML would have hidden it.
3. **Costing out caveats instead of filing them.** The single highest-value
   action in the phase was asking what it would cost to close an open issue.
4. **Re-deriving rather than patching.** After the bug was found, the
   instruction was to re-run the whole suite, not to fix the headline number.
   That is what established that the thesis was dead rather than merely weak.
5. **Accepting a negative result.** The paper now says a published result is
   correct, which is a harder sell than overturning it, but it is what the
   evidence supports.

The AI's contribution was search, extraction, implementation, and measurement.
The judgement that kept the project honest — that a claim contradicting a
published paper needs to be earned, and that an unexplained discrepancy is a
lead rather than a limitation — was the student's.
