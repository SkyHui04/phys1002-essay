# Gate 2 — Data, Baseline, and the Identifiability Result

**Date:** 2026-11-10 (revised after the IMF implementation fix)
**Status:** PASS on data, FAIL on the original thesis.
**Scripts:** `coding/extract_tables.py`, `coding/build_dataset.py`,
`coding/imf.py`, `coding/baseline.py`, `coding/pit_test.py`,
`coding/fig_baseline.py`
**Outputs:** `data/*.csv`, `results/pit_*.csv`, `results/rs_cloud_*.npz`,
`figures/fig1_baseline.*`, `figures/fig2_pit.*`

---

## 1. Verdict

**The original result was wrong.** An earlier version of this note claimed that
the published rejection of random sampling is not robust to the choice of IMF
variant, and that a four-segment Kroupa form gave $p = 0.19$. That number was
produced by a broken IMF implementation (§4). It does not survive.

With the IMF built correctly and validated against Weidner+2013's own anchors:

> **Random sampling is rejected under every published IMF convention, at every
> kernel bandwidth, and in every subsample, at $p < 10^{-3}$. Weidner+2013 are
> right.** The $p$-value nevertheless spans sixteen orders of magnitude across
> conventions, and one non-standard IMF shape reverses the *sign* of the
> discrepancy.

The paper's contribution therefore cannot be "the rejection is an artefact of
an unstated convention". §8 sets out what replaces it.

---

## 2. Data sources and extraction

Both compilations were parsed from the arXiv LaTeX source, not from rendered
HTML, so every number is traceable to a table cell.

| Catalogue | Source | Rows parsed | Rows kept |
|---|---|---|---|
| Weidner, Kroupa & Pflamm-Altenburg (2013), Table 4 | `arXiv:1306.1229`, `WKP_IMFpropornot_astroph.tex` | 139 | **127** |
| Maschberger & Clarke (2008), Appendix B | `arXiv:0808.4089`, `mmax_revised.tex` | 86 | **77** |

The parser handles the three numeric forms actually used in the sources
(`7_{-4}^{+8}`, `16 \pm 8`, `1.3\cdot10^{4} \pm 3000`), the age ranges
(`1-2`, `<1`, `2.6 \pm 0.8`), the `$^{\ast}$` / `$^{\dagger}$` flags, and the
one row that is wrapped across two source lines (Alicante 5). Greek letters are
preserved (`\rho Oph` → `ρ Oph`), because name matching depends on them.

**Checks performed:** 139 rows recovered from a table numbered 1–139 with no
gaps; no missing $M_{\rm ecl}$ or $m_{\max}$; the 40 `new_in_2013` and 73
`low_error` flags match the counts implied by the table footnotes. After
exclusions the sample is 127 clusters, of which 61 carry the `low_error` flag
and 110 have $M_{\rm ecl} > 50\,M_\odot$. These counts are unchanged from the
pre-fix analysis, so the sample definition is not implicated in the error.

---

## 3. Inclusion and exclusion rules

The two catalogues measure the relation differently and both contain nested or
repeated entries. The rules are mechanical so they can be audited
(`coding/build_dataset.py`).

**3.1 Nested apertures (Weidner+2013).** Taurus-Auriga appears as eight
sub-clusters *and* as a whole field; Cha I as three sub-clusters and a whole
field; IC 348 as two sub-clusters. Keeping both levels double-counts the same
stars and mixes a sub-region with the region. **Rule: within a duplicate group,
keep the entry with the largest $M_{\rm ecl}$** — i.e. the most complete
aperture. This removes 12 rows (8 Taurus, 3 Cha I, 1 IC 348) and keeps 127.

**3.2 Repeated measurements (M&C 2008).** The same cluster is measured by
several authors (NGC 7129 four times, NGC 2024 twice, IC 348 twice, Mon R2
twice, NGC 6530 twice, IRAS 02575+6017 twice, IRAS 02593+6016 twice).
**Rule: keep the most complete member count.** This removes 9 rows and keeps 77.

**3.3 Cross-catalogue identifications.** 24 M&C clusters are identified in
Weidner+2013 after name normalisation plus six explicit aliases
(`ρ Oph`↔`ρ Ophiuchi`, `σ Ori`↔`σ Orionis`, `Berkeley 86`↔`Ber 86`,
`BD 40 4124`↔`BD+40 4124`, `Ser SVS2`↔`Ser SVS 2`,
`Taurus-Auriga (whole field)`↔`Taurus-Auriga`). These are recorded in
`data/duplicates_resolved.csv`.

**3.4 Mass definitions.** Weidner+2013 tabulates an integrated $M_{\rm ecl}$
obtained by extrapolating the observed population with a canonical IMF.
M&C 2008 tabulates a membership number $n$ and converts with a mean stellar
mass of 0.36 $M_\odot$. The two are **not on a common mass scale**: for the 24
matched clusters the median $M_{\rm ecl}$ ratio is 0.58. This is a systematic,
not scatter, and it is carried forward rather than silently corrected.

---

## 4. The IMF, and the bug that produced the first result

### 4.1 What the IMF actually is

The random-sampling prediction is not one curve. It is a family indexed by the
IMF slopes and break points, and by which stars count towards $M_{\rm ecl}$.
Weidner+2013 Appendix A is explicit:

| segment | range | slope |
|---|---|---|
| 1 | 0.01 – 0.08 | $\alpha_0 = 0.30$ |
| 2 | 0.08 – 0.50 | $\alpha_1 = 1.30$ |
| 3 | 0.50 – 150 | $\alpha_2 = 2.35$ |

Three segments, a single power law from 0.5 to 150, and **no break at
$1\,M_\odot$**. The amplitudes of the segments are fixed by continuity at each
break — that is what "multi-part power law" means in the canonical IMF
definition.

### 4.2 The bug

`coding/imf.py` normalised each segment by its own number integral instead of
enforcing continuity at the breaks. That is not the Kroupa IMF. It is a
discontinuous mass function with far too few low-mass stars, and it inflates
$\langle m\rangle$ by roughly a factor of two:

| IMF | broken $\langle m\rangle$ | correct $\langle m\rangle$ |
|---|---|---|
| 3-segment, $\alpha_2 = 2.3$ | 0.7874 | **0.3838** |
| 4-segment, $\alpha = 2.7$ above 1 | 0.5705 | **0.2921** |

Since $N = M_{\rm ecl}/\langle m\rangle$, the predicted $m_{\max}$ was far too
low, and the observed $m_{\max}$ therefore appeared consistent with random
sampling. **The $p = 0.19$ result was an artefact of this error**, not a
property of the data.

### 4.3 Validation against three independent anchors

The corrected implementation reproduces all three quantities that
Weidner+2013 publish, simultaneously:

| quantity | W13 | reproduced |
|---|---|---|
| $\langle m\rangle$ over 0.1–150 (footnote, §4) | 0.61 | **0.6113** |
| $N_{\rm tot}$ at $M_{\rm ecl}=10^3$ (Table 1) | 1636 | **1636** |
| $m_{\max}$ quantiles at $10^3$ (Fig. 1) | 25 / 47 / 89 | **25.8 / 47.1 / 89.9** |

The earlier "reproduction failure" (§9 of the previous version of this note) was
ours. There is no inconsistency in W13. The apparent conflict between their
Table 1 and their Fig. 1 arose from mixing two different conventions: Table 1
counts only stars above $0.1\,M_\odot$ ($\langle m\rangle = 0.611$), whereas
Fig. 1 draws from the full 0.01–150 IMF ($\langle m\rangle = 0.360$). Both are
internally correct.

### 4.4 The convention space

| variant | slopes | range | $\langle m\rangle$ | $N(10^3)$ |
|---|---|---|---|---|
| `kroupa2001` | 0.3, 1.3, 2.30 | 0.01–150 | 0.3838 | 2606 |
| `kroupa2002` **(primary)** | 0.3, 1.3, 2.35 | 0.01–150 | 0.3601 | 2777 |
| `kroupa2002_m0.1` | 1.3, 2.35 | 0.10–150 | 0.6113 | 1636 |
| `salpeter` | 2.35 | 0.10–150 | 0.3559 | 2810 |
| `kroupa2001_4seg` *(not standard)* | 0.3, 1.3, 2.3, 2.7 | 0.01–150 | 0.2921 | 3424 |

The last row is retained only so that the sensitivity to an unphysical IMF
shape can be reported. **A break at $1\,M_\odot$ with $\alpha = 2.7$ above it is
not a published convention**; it was constructed from a misreading during the
first pass and should not be described in the paper as a literature variant.

---

## 5. The test

Binning is the weakness of the existing analyses: Zinnkann et al. (2026) bin in
$M_{\rm ecl}$ and use $\chi^2$; Weidner+2013 compute geometric distances to a
mean relation and run a KS test on those distances. Both throw away information
and neither has a null distribution that accounts for the mass errors.

**Statistic.** For each cluster $i$,

$$u_i = F(m_{\max,i} \mid M_{{\rm ecl},i})$$

where $F$ is the random-sampling distribution of $m_{\max}$ at that mass. Under
the null the $u_i$ are iid Uniform(0,1). The test is exact, uses every cluster
at its own mass, and the *shape* of the departure is interpretable: $u \to 0$
means $m_{\max}$ is too low, $u \to 1$ means too high.

**Implementation.** $F$ is estimated from $5\times10^5$ Monte Carlo clusters
with $N$ drawn from $\xi(N)\propto N^{-2}$, $N\in[10,10^6]$ (the WK05 recipe,
as stated in W13's footnote), by a Gaussian kernel in $\log M$ with bandwidth
0.249 dex — the median fractional mass error of the sample (77%). The kernel is
what makes the test error-aware: each cluster is compared only with simulated
clusters of similar mass.

---

## 6. Result

Adopted bandwidth 0.249 dex, $n = 127$.

| variant | $\langle m\rangle$ | KS $D$ | $p$ | median $u$ | frac $u<1/6$ | frac $u>5/6$ |
|---|---|---|---|---|---|---|
| `kroupa2001` | 0.384 | 0.359 | $3.6\times10^{-15}$ | 0.197 | 0.47 | 0.01 |
| `kroupa2002` | 0.360 | 0.308 | $3.2\times10^{-11}$ | 0.235 | 0.41 | 0.02 |
| `kroupa2002_m0.1` | 0.611 | 0.315 | $1.0\times10^{-11}$ | 0.220 | 0.43 | 0.02 |
| `salpeter` | 0.356 | 0.243 | $4.5\times10^{-7}$ | 0.322 | 0.32 | 0.02 |
| `kroupa2001_4seg` | 0.292 | 0.147 | $7.5\times10^{-3}$ | 0.553 | 0.09 | 0.14 |

Under the null, 16.7% of clusters should fall below the 1/6 quantile. Every
published convention gives 32–47%, and every one rejects. The direction is the
same everywhere: median $u < 0.5$, so the observed $m_{\max}$ sit *below* the
random-sampling expectation. This is exactly the published picture.

The non-standard variant is the only exception, and it fails in the opposite
direction (median $u = 0.55$, 14% above the 5/6 quantile) — which is a reason to
distrust it, not to prefer it.

---

## 7. Robustness

Full grid: `results/pit_robustness.csv`.

| variation | `kroupa2001` | `kroupa2002` | `kroupa2002_m0.1` | `salpeter` |
|---|---|---|---|---|
| bandwidth 0.15 | $6\times10^{-20}$ | $4\times10^{-15}$ | $8\times10^{-16}$ | $2\times10^{-9}$ |
| bandwidth 0.20 | $1\times10^{-17}$ | $2\times10^{-13}$ | $8\times10^{-14}$ | $2\times10^{-8}$ |
| bandwidth 0.25 | $4\times10^{-15}$ | $4\times10^{-11}$ | $1\times10^{-11}$ | $5\times10^{-7}$ |
| bandwidth 0.30 | $3\times10^{-12}$ | $7\times10^{-9}$ | $2\times10^{-9}$ | $1\times10^{-5}$ |
| bandwidth 0.35 | $9\times10^{-10}$ | $3\times10^{-7}$ | $2\times10^{-7}$ | $3\times10^{-4}$ |
| low-error subsample ($n=61$) | $1\times10^{-7}$ | $7\times10^{-6}$ | $3\times10^{-6}$ | $9\times10^{-4}$ |
| $M_{\rm ecl} > 50$ ($n=110$) | $6\times10^{-17}$ | $7\times10^{-13}$ | $2\times10^{-13}$ | $1\times10^{-8}$ |

**Every one of the 28 tests rejects at $p < 10^{-3}$.** The $p$-value spans
sixteen orders of magnitude, from $9\times10^{-4}$ to $6\times10^{-20}$, but
the sign never changes. The low-error subsample, which is the cleanest test,
gives $7\times10^{-6}$ — not $0.41$ as previously reported.

---

## 8. Where the discrepancy actually lives

The rejection is not uniform in mass. Splitting the `kroupa2002` PIT by $M_{\rm ecl}$:

| $M_{\rm ecl}$ range | $n$ | median $u$ | frac $u<1/6$ | observed / predicted median $m_{\max}$ |
|---|---|---|---|---|
| 1–30 | 8 | 0.41 | 0.13 | 1.01 |
| 30–100 | 28 | 0.50 | 0.14 | 1.23 |
| 100–300 | 15 | 0.32 | 0.33 | 0.76 |
| 300–1000 | 21 | 0.39 | 0.19 | 0.75 |
| $>1000$ | 55 | **0.08** | **0.69** | **0.46** |

**The test is decided by the 55 clusters above $10^3\,M_\odot$.** Below
$100\,M_\odot$ the data are consistent with random sampling (median $u \approx
0.4$–$0.5$, ratio $\approx 1.0$). Above $10^3\,M_\odot$ the observed $m_{\max}$
is a factor **2.2** below the predicted median, and 69% of those clusters fall
below the 1/6 quantile.

A factor 2.2 in $m_{\max}$ corresponds to about 0.34 dex. That is larger than
any IMF convention can absorb: moving $\langle m\rangle$ from 0.36 to 0.61 — the
full range of published conventions — shifts the predicted $m_{\max}$ by a
factor $1.7^{1/1.35} \approx 1.5$, i.e. 0.17 dex, which closes only half the
gap.

This reframes the question. The high-mass deficit is a property of the
**$M_{\rm ecl}$ scale at high mass**, and $M_{\rm ecl}$ is not measured there —
it is extrapolated from observed star counts assuming a canonical IMF. Testing
the IMF against a mass scale built from that same IMF is circular, and the
circularity bites hardest exactly where the rejection comes from.

---

## 9. A second systematic: the two catalogues disagree

For the 24 clusters measured in both compilations, the M&C $m_{\max}$ is higher
than the Weidner+2013 value in 21 cases, with a median ratio of **1.43** and a
median absolute difference of **0.16 dex**.

| Quantity | Median ratio (M&C / W13) | Range |
|---|---|---|
| $m_{\max}$ | 1.43 | 0.67 – 2.53 |
| $M_{\rm ecl}$ | 0.58 | 0.06 – 2.51 |

The entire dispute is about effects of order 0.1–0.2 dex. **The
inter-catalogue systematic on $m_{\max}$ alone is 0.16 dex**, half the size of
the high-mass deficit and comparable to the signal. This result is untouched by
the IMF bug: it is computed from tabulated values only.

---

## 10. What this changes in the plan

1. **The thesis is dead in its previous form.** "The rejection is not robust to
   the IMF convention" is false. Do not draft that paper.
2. **The surviving claim is about localisation and circularity.** The rejection
   is real, robust, and driven entirely by $M_{\rm ecl} > 10^3\,M_\odot$, where
   the observed $m_{\max}$ is a factor 2.2 below prediction. Since $M_{\rm ecl}$
   at those masses is IMF-extrapolated, the test is not independent of the
   hypothesis it tests.
3. **The selection model is back in the headline.** The high-mass clusters are
   also the ones most affected by incompleteness: a cluster's $M_{\rm ecl}$ is
   inferred from the stars actually counted, and the most massive stars are the
   hardest to census. This is now a *mechanism*, not a nuisance.
4. **`kroupa2002` (0.01–150, $\alpha_2 = 2.35$) is the primary IMF**, because it
   is the one W13 define and the one that reproduces their Fig. 1. The
   `_m0.1` variant is the systematic that tests the mass-scale convention.
5. **The non-standard $\alpha = 2.7$ variant must be demoted** to a labelled
   sensitivity check, or dropped. It cannot carry an argument.
6. **The $p$-value span is still worth reporting**, but as a statement about
   the precision of the evidence (17 orders of magnitude), not about the
   verdict.

---

## 11. Open issues

1. **Quantify the circularity.** Build $M_{\rm ecl}$ from the observed star
   counts the way W13 do, with an explicit IMF, and propagate that into the
   PIT. If the high-mass deficit shrinks, the circularity is demonstrated.
2. **Mass errors are large** (median 77%), which limits the power of any test.
   The PIT is error-aware through the kernel, but a full hierarchical model
   with per-cluster mass likelihoods is the correct treatment.
3. **The M&C 0.36 $M_\odot$ convention** is close to the correct 0.01–150
   $\langle m\rangle = 0.360$, which suggests they are consistent after all.
   The earlier note that "no IMF we can construct gives 0.36" was a consequence
   of the same bug and should be withdrawn.
4. **The 24-cluster cross-match is small.** It establishes the existence of the
   systematic but not its mass dependence.
5. **The high-mass subsample is 55 clusters** and carries the whole result. Any
   statement about the rejection is a statement about those 55 objects.
6. **No selection model yet.** Gate 2 established the data and the null; the
   cluster-inclusion selection function is Gate 3.
