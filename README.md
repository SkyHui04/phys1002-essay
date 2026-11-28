# The most massive stars in young star clusters

## Course context

This paper was written for PHYS1002 at the Hong Kong University of Science and Technology (HKUST). The course's AI-assisted research essay assignment required two submissions:

1. A [research paper](research-paper.pdf) that poses a research question, makes an original contribution supported by evidence and prior literature, and follows the standards of a chosen journal. This paper uses *Monthly Notices of the Royal Astronomical Society* (MNRAS) as its writing model.
2. A [research note](research-notes.pdf) that explains the research problem and the student's contribution, justifies the target journal and paper length, documents the AI tools and prompts used, and discusses at least two substantive revisions.

## Research question

How well do models of stellar sampling describe the relation between the most massive star in a young cluster ($m_{\max}$) and the cluster's stellar mass ($M_{\rm ecl}$)? The analysis tests how much of the apparent shortfall in $m_{\max}$ at high cluster masses can be explained by which clusters were included in the published catalogue or by the use of an assumed initial mass function (IMF) to estimate cluster masses.

## Main findings

- In the primary catalogue, the 55 clusters above $10^3\,M_\odot$ have observed maximum stellar masses about 46% of the random-sampling prediction at the median. Clusters below $100\,M_\odot$ are consistent with random sampling in this analysis.
- The tested cluster-inclusion thresholds cannot explain the median high-mass deficit. Applying the same IMF-dependent mass estimator to the simulations and accounting for cluster mass errors explains about 22% of the deficit; the corrected test still rejects the random-sampling null ($p = 3\times10^{-4}$).
- A model in which the upper IMF limit varies with cluster mass fits the full sample of 120 clusters aged 5 Myr or younger better than universal-IMF random sampling. Above $10^3\,M_\odot$, the two models are effectively tied (Bayes factor 1.19), and none of the tested models meets the preregistered high-mass predictive criterion.

## Repository guide

| Path | Contents |
| --- | --- |
| [`data/`](data/README.md) | Source-table CSVs, the unified cluster catalogue, duplicate decisions, and data provenance. |
| [`coding/`](coding/README.md) | Python scripts, shared analysis code, and the full run order. |
| [`results/`](results/README.md) | Numerical outputs for the baseline, selection, mass-estimation, and model-comparison analyses. |
| [`figures/`](figures/) | Figures from the analysis in PDF and PNG format. |
| [`doc/`](doc/) | Preregistrations, the reference ledger, and literature claim checks. |

To inspect the evidence directly, start with the [baseline uniformity tests](results/gate2/pit_summary.csv), [selection-model evidence](results/gate3/selection_evidence_threshold.csv), [mass-estimator correction](results/gate4/pit_circularity.csv), and [Bayesian model comparisons by mass range](results/gate5/splits.csv).

## Reproduce the analysis

Run the scripts from the repository root. The local analysis environment uses Python 3.10. On macOS or Linux, set up a virtual environment and run the random-sampling baseline and its probability integral transform (PIT) test:

```sh
python3.10 -m venv .venv
source .venv/bin/activate
python -m pip install numpy scipy pandas matplotlib emcee dynesty

python coding/gate2/baseline.py
python coding/gate2/pit_test.py
```

The baseline can start from the prepared CSVs in `data/`. The PIT test checks whether the observed stellar maxima have uniform percentiles under the model, conditional on cluster mass. See the [script run order](coding/README.md) for the selection model, the cluster-mass correction, the age-aware Bayesian comparisons, and figure generation. The [results guide](results/README.md) describes the outputs and regeneration steps.

For a complete rebuild from the published tables, download and unpack the arXiv source packages so these files are available locally before following the extraction and analysis steps:

| Catalogue | Local source path |
| --- | --- |
| Weidner, Kroupa & Pflamm-Altenburg (2013), Table 4 — [paper](https://arxiv.org/abs/1306.1229), [source](https://arxiv.org/src/1306.1229) | `data/raw/1306.1229/WKP_IMFpropornot_astroph.tex` |
| Maschberger & Clarke (2008), Appendix B — [paper](https://arxiv.org/abs/0808.4089), [source](https://arxiv.org/src/0808.4089) | `data/raw/0808.4089/mmax_revised.tex` |

The Weidner et al. catalogue is the primary sample. The Maschberger & Clarke catalogue provides a cross-check at lower masses and contains only one cluster above $10^3\,M_\odot$.
