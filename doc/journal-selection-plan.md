# Journal and article-type selection

## Scope

Choose a provisional journal and article type as a model for the PHYS1002 course essay, using the documented project constraints.

## Steps

- [x] Read `contexts/0-condensed-context.md` and record the topic, audience, assignment requirements, and unresolved constraints.
- [x] Build a shortlist of journal and article-type pairs and verify their fit against official guidance and, where useful, a published example.
- [x] Compare the strongest pairs and record a provisional choice, runner-up, and implications for structuring the essay.
- [x] Verify the written recommendation against the project constraints and report the outcome.

## Project brief

- The paper reanalyses the relation between maximum stellar mass and young-cluster mass, mainly in Weidner et al. (2013). Its central result is that the ranking across the full age-cut catalogue and the models’ ability to reproduce the high-mass deficit differ. The tested monotone inclusion threshold cannot generate the median deficit, and modelling IMF-dependent mass estimation only partially alleviates it.
- The intended journal readership is stellar populations, star formation, and cluster researchers. The writer is comfortable with statistics and Monte Carlo methods; explain the astrophysical assumptions and the meaning of the statistical diagnostics for this audience.
- The course asks for a paper modelled on a journal’s standards and a separate research note. Note §B needs a journal and length rationale. The condensed brief gives no course word cap. Both deliverables need the author’s name, SID, and title.
- Use the literature audit’s narrower framing: the strongest deficit above 1,000 solar masses is a result of this reanalysis. Describe the specific W13 tests and the gap between relative fit and predictive adequacy without claiming that earlier work overlooked selection, conditional percentiles, or IMF-dependent cluster mass estimates.

## Shortlist and sources

| Journal and article type | Fit and tradeoff |
| --- | --- |
| **Monthly Notices of the Royal Astronomical Society (MNRAS) — Paper** | Original observational or theoretical work in astronomy and astrophysics. [Author instructions](https://academic.oup.com/mnras/pages/general_instructions) (§§1.2, 2.3, 2.9) set no page limit for Papers, ask for concision and a single-paragraph abstract normally at most 250 words, specify 1–6 keywords, and require a Data Availability Statement. Same journal as [Weidner et al. (2013), 434, 84–101](https://doi.org/10.1093/mnras/stt1002), the primary catalogue and direct precedent, and [Maschberger & Clarke (2008), 391, 711–717](https://doi.org/10.1111/j.1365-2966.2008.13903.x), the contrasting analysis and source of the secondary catalogue. The published page spans are examples, not length targets. |
| **Astronomy & Astrophysics (A&A) — regular paper** | Strong topical fit: [Zinnkann et al. (2026), A&A 709, A4](https://doi.org/10.1051/0004-6361/202556969) tackles the same sampling debate through integrated observables in extragalactic LEGUS clusters. Its recent treatment is a useful comparator, though the MNRAS papers are more direct templates for a Galactic catalogue reanalysis. [A&A’s length policy](https://www.aanda.org/2025-press-releases/3045-shaping-a-sustainable-future-for-a-a-new-policy-on-paper-length) gives regular papers a 12-page main-body and 8-page appendix threshold for overlength charges. |
| **The Astrophysical Journal (ApJ) — regular research article** | Its [scope](https://journals.aas.org/astrophysical-journal/) covers the work and [AAS manuscript guidance](https://journals.aas.org/manuscript-preparation/) supports full methods and a single-paragraph abstract of at most 250 words. A viable general format; the MNRAS and A&A precedents give more direct guidance for writing this particular paper. |
| **MNRAS — Letter** | Same readership, but the [five-page maximum](https://academic.oup.com/mnras/pages/general_instructions) gives less room to explain how the sample, selection model, mass estimator and predictive checks limit the conclusion. |

## Provisional choice and writing implications

Use **MNRAS — Paper** as the course model. It has the strongest match to the primary dataset and the statistical debate the essay revisits. Use Weidner et al. for how the cluster compilation and sampling question are introduced, and Maschberger & Clarke for an example of a concise reanalysis that foregrounds the implications of catalogue selection. **A&A — regular paper** is the runner-up; use Zinnkann et al. as a recent scientific comparator while distinguishing its integrated LEGUS observables from the resolved stellar maxima tested here.

Budget **3,500–4,500 words of main text**, aiming at about 4,000. For this estimate, count the introduction through conclusions; exclude the abstract, captions, tables, references, and appendices. This is a working target for the assignment. MNRAS asks for concision and sets no page limit for Papers; the condensed course brief does not specify a word cap.

| Main-text section | Draft budget | What belongs there |
| --- | ---: | --- |
| Introduction | 650 | Define the IMF and the sampling question; explain what earlier studies established and why localisation matters. |
| Data and sample | 450 | Establish catalogue provenance, age cut, and why the secondary catalogue is a limited cross-check. |
| Methods | 1,000 | Define the conditional percentile diagnostic, what the selection test assumes, how simulated masses are estimated, and how the generative models and two performance criteria are compared. |
| Results | 1,200 | Locate the deficit, quantify how much survives the two checks, and show the whole-sample and high-mass comparisons side by side. Keep the principal predictive check here. |
| Discussion | 600 | Explain what the catalogue can distinguish, how systematics limit inference, and why untested mechanisms such as dynamical ejection remain open. |
| Conclusions | 150 | State the overall preference and the failed high-mass adequacy check in plain language. |

Put extended derivations, prior-sensitivity grids and recovery details in appendices. Keep the assumptions and enough information to interpret the main diagnostics in the body. The abstract should foreground that a mass-dependent upper IMF limit leads over the full age-cut W13 sample, is effectively tied with the random universal-IMF model above 1,000 solar masses, and that no tested model reaches the preregistered high-mass adequacy threshold. Qualify the selection result as applying to the tested monotone inclusion model. Describe the mass-estimator result separately from the model-ranking results; the corrected baseline rejection and the relative ranking answer different questions.

Use the [MNRAS LaTeX class](https://ctan.org/pkg/mnras), numbered sections, Harvard author–year references, a single-paragraph abstract of up to 250 words as the working limit, and 1–6 journal keywords. Add a **Data availability** statement after the acknowledgements identifying the source catalogues and accurately describing access to the derived data and code. Use the [OUP journals AI disclosure guidance](https://academic.oup.com/pages/for-authors/journals/preparing-and-submitting-your-manuscript/ai-principles-for-oxford-journals/policy-on-ai-use-and-disclosure-for-oxford-journals-authors) to model the paper’s AI disclosure; the actual prompts and the account of substantive revisions belong in the separate course note (§§C–D).

### Working wording for research note §B

> I chose *Monthly Notices of the Royal Astronomical Society* and its **Paper** article type. MNRAS published both Weidner et al. (2013), whose young-cluster catalogue is the main dataset, and Maschberger & Clarke (2008), whose reanalysis illustrates why cluster selection matters to this debate. I am aiming for about 4,000 words of main text. This gives me room to establish what earlier studies found, explain the selection and mass-estimation checks, and show why the model that fits best overall still does not reproduce the high-mass deficit. Extended derivations and sensitivity checks can go in appendices. MNRAS sets no page limit for Papers but asks that they be concise; the word count is my working target for this essay.

## Verification

The section budgets sum to 4,050 words. The recommendation keeps the course note separate from the paper, preserves the course identification requirements, and gives the literature review and evidence space in the main text. The length remains provisional because no course word cap is given in the condensed context. Journal guidance and the three precedent citations were checked on 2026-11-27.
