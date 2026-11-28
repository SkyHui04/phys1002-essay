# AI collaboration log 4 — Gate 4 mass-estimation circularity

**Conversation started:** 2026-11-24 19:03:02.919 HKT (UTC+08:00), from the OpenCode session creation timestamp. The first user message arrived at 19:03:03.301 HKT. The Gate 4 analysis and follow-up took place on 24 November; this log was written on 29 November. All times below are HKT.

## Work planned and completed (research note §A)

Gate 4 asked how much of the low median probability integral transform (PIT) among the 55 Weidner et al. (2013, W13) clusters above \(10^3\,M_\odot\) could be explained by IMF-dependent cluster-mass estimation. A PIT value is the percentile of a cluster's observed maximum stellar mass \(m_{\max}\) under the random-sampling prediction at its reported cluster mass. The baseline uses simulated true masses, while most reported W13 masses in this bin are consistent with an extrapolation from a stellar census. The contribution was to quantify the effect of this mismatch in W13 using the same census estimator on the simulated clusters.

The author chose deterministic re-derivation and a full Gate 4 package, with the decision rule fixed before inspecting the corrected PIT and a main-run budget of about ten minutes. The assistant consulted W13 §2 and Appendix A, implemented the census parser and estimator, generated the census columns for the Monte Carlo clouds, and ran the PIT, sensitivity and recovery checks. The outputs were the [pre-registration](../gate4-preregistration.md), [code](../../coding/gate4/), [results](../../results/gate4/), [Figure 5](../../figures/fig5_circularity.pdf), [memo](../../contexts/2-gate4-circularity.md), updated READMEs and the [execution plan](../plans/gate4-plan.md), originally maintained in `temp/plan.md`.

The pre-specified high-mass median PIT, \(\Delta\), rose from 0.079 to 0.171 with estimator-consistent conditioning and per-cluster mass-error bandwidths. That closed about 22% of the baseline gap to 0.5. The cluster-bootstrap 95% interval for the corrected median was \([0.108,0.203]\); the nominal full-catalogue KS \(p\)-value was \(3.05\times10^{-4}\). The result stayed below the pre-registered 0.25 cutoff for an insufficient correction and far below the 0.434 threshold for an adequate explanation, which also required KS \(p>0.05\). Across the four matched IMF conventions, the corrected median ranged from 0.131 to 0.225 ([PIT results](../../results/gate4/pit_circularity.csv), [bootstrap results](../../results/gate4/delta_null.csv)).

## AI tools and exact user messages (research note §C)

OpenCode session records identify **DeepSeek V4.1 Flash** (`opencode/deepseek-v4.1-flash-free`, `default`) for planning, implementation, analysis and the 24 November follow-up, and **GPT-6.2 Sol** (`github-copilot/gpt-6.2-sol`, `high`) for compiling this log. The analysis used Python, NumPy and SciPy for simulation, PIT and recovery, and Matplotlib for Figure 5.

**24 November, 19:03:03 — start Gate 4**

```text
Understand the project. Identify "Quantify the circularity" from the remaining task. Run this as a long task.
```

In the clarification form, the author selected these options (labels verbatim):

- `Yes, read all listed`
- `Deterministic re-derivation`
- `Decide after reading W13`
- `Full gate 4 package (Recommended)`
- `Yes, pre-register (Recommended)`
- `Under ~10 min`

**24 November, 21:28:17 — request a brief project handoff**

```text
Tell me briefly what will be the next step for the project?
```

The reply suggested incorporating the Gate 4 finding into the paper and identified the hierarchical model comparison as the next substantive task. The message requested a status summary; no further analysis was commissioned in that exchange.

**29 November, 01:05:27 — write the research-note log**

```text
Write a log summary and save it to “doc/ai-log-summaries”. Document things that will be relevant to the research note according to “doc/old-contexts/0-project-guidelines.md”. You should only cover contents that was planned and executed during this phase / AI session. Also note the date where the conversation started. Record the exact user message. Use “doc/ai-log-summaries/3-gate3-selection-and-claim-revision.md” as an example.
```

## Substantive revisions (research note §D)

### 1. Check where the census formula fits before applying the correction

The initial premise treated W13's tabulated masses as census extrapolations. The author deferred the recipe choice until the source had been read. The assistant checked W13 §2 and Appendix A against Table 4 and implemented counts above a threshold, counts in a bounded interval, and extrapolation from the observed stellar mass for two rows. A single formula applied indiscriminately would have used census information that did not reproduce some tabulated masses.

Of the 114 clusters with a usable census, 104 reproduced the tabulated mass within 0.15 dex under the adopted IMF. The run applied simulated estimator conditioning to those 104; the other 23, including 13 without a census, retained true-mass conditioning on the model side. In the high-mass bin this was a 51/4 split. The [validation table](../../results/gate4/estimator_validation.csv) makes each choice traceable. Agreement within tolerance is a check on the reconstruction; it does not independently verify the masses or their provenance.

### 2. Separate changing the conditioning variable from changing the error bandwidth

The main correction combined two changes. The per-cluster bandwidths had a median of 0.301 dex, compared with the baseline's fixed 0.249 dex. To see which change drove the result, the assistant compared both with the bandwidth-only run and added a labelled post-hoc fixed-bandwidth run ([amendment A3](../gate4-preregistration.md#9-amendments)). The median was 0.142 when only the bandwidth changed and 0.098 when only estimator conditioning changed at the baseline bandwidth. The latter shift closed about 4% of the baseline gap, compared with 22% for the joint change. The pre-registered main comparison stayed in place.

This distinction changes the claim for the paper: the joint correction reduced the observed deficit \(0.5-\Delta\), and the fixed-bandwidth diagnostic found a smaller shift. The shift showed no clear increase with the census threshold (Spearman \(\rho=-0.14\), \(p=0.34\), comparing estimator and true-mass conditioning at the same per-cluster bandwidths). These results do not establish which physical or statistical mechanism dominates. The result is specific to the tested W13 estimator and error treatment; it does not identify a sampling law or test dynamical ejection.

### 3. Calibrate the old and corrected statistics separately

An early recovery run drew mock maxima using the per-cluster bandwidths but evaluated the estimator-conditioned CDF at the fixed baseline bandwidth. The assistant checked the draw and evaluation kernels and used matching bandwidths for the corrected statistic. The [pre-registration amendments](../gate4-preregistration.md#9-amendments) record the fix (A2) and clarify that the check for centring near 0.5 applies to the corrected statistic (A1). The final [recovery run](../../results/gate4/recovery.csv) gave null medians of 0.427 for the baseline statistic and about 0.49 for the corrected statistic. None of the 40,000 conditional replicates had a median as low as the observed value for either statistic. That count describes the finite simulation; the recovery drew from the Monte Carlo cloud at the observed census design. The bootstrap interval above describes variation across observed clusters and is separate from these null distributions.

The run also detected a synthetic shift obtained by multiplying mock \(m_{\max}\) values by 0.46 at fixed conditioning design. This checked sensitivity to that imposed shift. The alternative-IMF runs were reported separately as mismatch diagnostics; they did not simulate optimal or sorted sampling.

## Reproducibility checks completed in this session

The five census-augmented clouds reproduced the baseline simulated masses and maxima exactly. The shared PIT self-test passed, and the regenerated Gate 2 summary matched the frozen comparison entries. The plan, diagnostics and data behind the figure are available from the [Gate 4 memo](../../contexts/2-gate4-circularity.md#9-reproduce).
