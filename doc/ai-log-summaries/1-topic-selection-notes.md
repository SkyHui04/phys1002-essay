# Research Note — Topic Selection Phase

**Phase:** Choosing the research question and committing to a direction
**Date:** 2026-11-09
**AI tool:** OpenCode (agent harness), model DeepSeek V4.1 Flash Free
**Materials consulted by the AI:** `project-guidelines.md`, `personal-profile.md`, arXiv API, arXiv HTML (ar5iv), VizieR (CFA mirror)

---

## 1. Goal of this phase

Move from "I am a beginner and do not know what to research" to a **specific, feasible, skills-matched research question** with evidence that the necessary data exist. The phase ended with a committed direction: the maximum stellar mass–cluster mass (\(m_{\max}\)–\(M_{\rm ecl}\)) relation.

---

## 2. Conversation flow

| Step | What happened | Who drove it |
|---|---|---|
| 1 | Read the brief and summarised the requirements without starting research | Student instructed "understand only" |
| 2 | Identified the student's actual skills (probability, statistical inference, Monte Carlo, importance sampling, Python) | AI located `personal-profile.md`; student had pointed to the wrong file |
| 3 | Generated four candidate directions matched to those skills | AI |
| 4 | Rejected the first presentation as too shallow; asked for a structured breakdown (question / work / skills / other) | Student |
| 5 | Asked for a layman-level explanation, a "sell", and an explicit statement of research gaps | Student |
| 6 | Remained undecided; AI reduced the choice to two finalists and proposed a 45-minute "taste test" | Student deferred; AI reframed |
| 7 | Leaned toward the upper stellar mass topic; asked for a data-availability check before committing | Student |
| 8 | Verified that the key data already exist as published tables; committed to the direction | AI checked; student decided |

The important pattern: the student did **not** accept the AI's first recommendation. The AI initially recommended the Planet Nine topic; the student kept asking for more decision-relevant information, then chose the upper stellar mass topic instead. The AI's role was to generate and structure options, translate jargon, and verify feasibility — not to make the final choice.

---

## 3. Prompt log (verbatim)

| # | Prompt | Purpose | Effect |
|---|---|---|---|
| 1 | "Read project-guidelines.md to understand the project requirement. Just understand the content for now. Do not starting researching or writing the essay." | Establish scope; prevent premature work | AI produced a requirements summary only |
| 2 | "Let's start with topic selection. First, as a beginner, I dont know what type of topics to choose or what directions I should take, such that I can produce an original piece of research work. Second, I wish the topic I choose is tailored to my own skillset, which I have noted down in `project-guidelines.md`. Please guide me to take my first step in this project. thx xoxo" | State the real constraint: beginner + specific skills + need for originality | AI found the skills in `personal-profile.md` and proposed four directions |
| 3 | "Before I decide, I wish to see a breakdown of the four suggested topics: (1) the proposed research question, (2) the work / research required, (3) how it relates to my skills, (4) other important things about the topic, if any." | Force a comparable structure across options | AI produced a four-part breakdown of each topic |
| 4 | "Before I commit, I want you to explain all four of these topics in laymen term. I assume I have sufficient undergraduate-level computer science and math knowledge, high-school level physics knowledge, and common sense non-academic level astronomy knowledge. Also try to (breifly) sell it to me why it's an interesting topic. Also identify what gaps exist in current research that our paper can contribute to." | Set the explanation level; demand a gap analysis, not just description | AI rewrote each topic in plain language, added a "why interesting" pitch, and listed candidate gaps |
| 5 | "Still undecided" (answer to a structured choice question) | Signal that the options were still not decision-ready | AI eliminated two on constraints and reduced the choice to Planet Nine vs. upper stellar mass |
| 6 | "I think I am leaning towards Upper stellar mass. Help me quickly check the availability of key data for such analysis." | Test feasibility before committing | AI searched arXiv and confirmed that the main data already exist as published tables |
| 7 | "Right now, I want you to summarise our session so that I can continue the literature review work on another session..." | Preserve context across sessions | AI created `literature-review-context.md` |

---

## 4. Decisions and revisions

### Revision 1 — From a menu of topics to a structured comparison
- **Issue:** the first list of four topics was accurate but not decision-ready. It did not separate the research question, the actual work, the skills fit, and the risks.
- **AI use:** asked for a fixed four-part breakdown for every option.
- **Evaluation:** the structure made the trade-offs visible (e.g. compute-heavy vs. data-heavy vs. crowded literature).
- **Decision:** keep all four options alive for one more round, but compare them on the same axes.
- **Effect:** shifted the discussion from "which topic sounds nice" to "which work do I actually want to do."

### Revision 2 — From expert summary to layman explanation plus gap analysis
- **Issue:** the structured breakdown still assumed too much astronomy. It also described topics without saying what was genuinely unresolved.
- **AI use:** asked for a layman-level explanation, an explicit "why it is interesting" pitch, and a list of current research gaps.
- **Evaluation:** checked whether each claimed gap was specific enough to be testable (a number, a null hypothesis, a dataset).
- **Decision:** the upper stellar mass topic emerged as the one with the cleanest statistical core and the lowest compute risk.
- **Effect:** the choice narrowed from four to two.

### Revision 3 — From two finalists to a data-feasibility check
- **Issue:** the remaining risk was whether the data for the upper stellar mass analysis actually existed and was usable.
- **AI use:** asked for a quick availability check before committing.
- **Evaluation:** the AI searched arXiv and inspected the actual tables.
- **Finding:** the main compilation already exists — Weidner, Kroupa & Pflamm-Altenburg (2013), Table 4, with at least 132 Galactic clusters and columns for \(M_{\rm ecl}\), \(m_{\max}\), age, distance, and spectral type; plus an independent cross-check in Maschberger & Clarke (2008), Appendix B, with roughly 90 clusters. This changed the risk assessment: the project is a **reanalysis of published tables**, not a from-scratch data compilation.
- **Decision:** commit to the upper stellar mass direction.
- **Effect:** the literature review can start from a known data landscape rather than a search for data.

---

## 5. How the AI was evaluated

- **Skills matching:** the AI's first suggestion (Planet Nine) was checked against the student's stated skills and rejected in favour of a topic with a cleaner statistical core.
- **Originality:** the AI was required to name specific gaps, not just assert that a topic was "interesting."
- **Feasibility:** the AI's claims about data availability were checked against arXiv tables rather than accepted from memory.
- **Uncertainty:** the AI flagged that its gap statements came from general knowledge and had not yet been verified by a full literature review.
- **Correction:** the AI initially looked for the skills in `project-guidelines.md`; it found them in `personal-profile.md` and said so. This is a small example of the AI checking its own assumptions rather than silently proceeding.

---

## 6. Limitations of this phase

- Topic suggestions were generated from the AI's general knowledge, not from a systematic literature search.
- The data check used arXiv abstracts and HTML tables; the full papers have not been read.
- The candidate gap — a selection-aware hierarchical Bayesian comparison of the competing \(m_{\max}\)–\(M_{\rm ecl}\) models — is **not yet confirmed as novel**. A targeted literature search is the first task of the next phase.
- No code or data extraction has been done yet.

---

## 7. What this phase demonstrates

The student directed the collaboration by:

1. **Specifying constraints up front** (beginner level, specific mathematical skills, need for originality).
2. **Refusing to decide on a superficial summary** — twice asking for more structure and more explanation.
3. **Separating "interesting" from "feasible"** by requiring a data check before committing.
4. **Overriding the AI's recommendation** when the evidence pointed elsewhere.
5. **Preserving the reasoning trail** for the research note, including the prompts and the revisions.

The AI's contribution was option generation, structured comparison, jargon translation, and a feasibility check. The scientific judgement — which trade-off mattered, and which topic to commit to — remained with the student.
