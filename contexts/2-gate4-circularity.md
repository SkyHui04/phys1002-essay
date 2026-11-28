# Gate 4 — the \(M_{\rm ecl}\) circularity

*Task 2 of §4 in `contexts/0-condensed-context.md`. Pre-registered in
`doc/gate4-preregistration.md`; this file reports against it. Numbers below are
from `results/gate4/` at the versions in §8.*

## 1. What Gate 4 had to decide

The accepted test conditions on \(M_{\rm ecl}\). Above \(10^3\,M_\odot\)
almost none of those masses is measured: they are extrapolated from a published
star count and a canonical IMF (Weidner+2013, hereafter W13). The Monte-Carlo
null \(F(m_{\max}\mid M_{\rm ecl})\) is built with \(M_{\rm ecl}\) equal to the
**true** cluster mass, so data and model condition on different variables. The
question was not whether that is a flaw — it is — but whether it is *large
enough* to account for the deficit:

> median \(u = 0.079\), observed/predicted median \(m_{\max}=0.46\), at
> \(M_{\rm ecl}>10^3\,M_\odot\), \(n=55\).

The pre-registered statistic is \(\Delta={\rm median}(u\mid M_{\rm ecl}>10^3)\),
whose null under a correct model is \(0.5\). The published value is
\(\Delta_{\rm base}=0.079\). "Explains" required \(\Delta_{\rm corr}\ge0.434\);
"cannot explain" required \(\Delta_{\rm corr}\le0.25\) with a calibrated 95%
interval excluding \(0.434\).

**Verdict: the circularity cannot explain the deficit.** The estimator-consistent
model gives \(\Delta_{\rm corr}=0.171\) (bootstrap 95% \([0.108,0.203]\)), i.e.
\(f_{\rm explained}=0.22\) of the gap. The corrected statistic's own null sits at
\(0.487\) \([0.388,0.613]\); the observed \(0.171\) is below its 5th percentile
(\(P<2.5\times10^{-5}\)). The deficit shrinks by about a fifth and survives.

## 2. The estimator is recovered (this licenses everything else)

W13 §2 and Appendix A give, for a count \(N_{\rm obs}\) above \(m_{\rm lo}\) (or
in \([m_{\rm lo},m_{\rm hi}]\)),

\[
M_{\rm ecl}=c_v\,N_{\rm obs},\qquad
c_v=\frac{\langle m\rangle_v}{\Phi_v(m_{\rm hi})-\Phi_v(m_{\rm lo})},
\tag{1}
\]

and for the two rows that quote a stellar mass above a limit,
\(M_{\rm ecl}=M_{\rm obs}(>m_{\rm lo})/f_{{\rm mass},v}(m_{\rm lo},m_{\rm hi})\).
`coding/gate4/counts.py` parses all 112 distinct census strings in
`data/weidner2013_table4.csv` (grammar: `N > lo`, `N >= lo M_`, `N +- e > lo`,
`N > lo / M > lo2`, `N (lo - hi)`, `N +- e (lo - hi)`, `MASS M_ > lo`,
`A - B > lo`, `-`); none is unparsed. Thirteen clusters have no census at all.

Applying eq. (1)–(2) with the canonical `kroupa2002` IMF reproduces the
tabulated mass for **104 of the 114 clusters that have a census (91%)** within
0.15 dex. That tolerance is 3× the largest rounding-plus-convention discrepancy
found in spot checks. The branch rule was fixed in the pre-registration before
this was measured: estimator branch if the census exists and
\(|\log_{10}(M_{\rm implied}/M_{\rm tabulated})|\le0.15\) dex, literature branch
otherwise. The split is **104 estimator / 23 literature**; in the decisive
\(M_{\rm ecl}>10^3\) bin it is **51 / 4**.

The ten estimator-branch failures are all explainable and are listed in
`results/gate4/estimator_validation.csv`: they are literature masses with large
quoted errors (HD 52266 and HD 57682 are both \(400\) with a census implying
\(\sim165\); HD 153426 is \(500\) vs \(206\)), or a census that cannot be the
source of the tabulated value (NGC 637 quotes a stellar mass, not a count).
None of them is a parse failure. This matters because the whole gate rests on
eq. (1) being the actual provenance of the tabulated numbers: at 91% recovery it
is, and the exceptions are identifiable rather than diffuse.

The per-cluster uncertainty follows W13's own recipe: 50% membership
contamination (lower limit) and "all stars unresolved binaries" (upper limit),

\[
M_{\rm lo}=\tfrac12(M_{\rm inf}-c\,\sigma_N),\qquad
M_{\rm hi}=2\,(M_{\rm inf}+c\,\sigma_N),\qquad
\sigma_{\log M}=\tfrac12\log_{10}\frac{M_{\rm hi}}{M_{\rm lo}} .
\tag{2}
\]

The median is **0.301 dex**, 20% larger than the 0.249 dex global bandwidth
used by the accepted test. That difference is not cosmetic (see §4).

## 3. Two mechanisms, and which one is real

The pre-registration named two effects with **opposite signs**, before measuring
either:

- **E1, attenuation.** \(M_{\rm ecl,inferred}\) is a noisy proxy for the true
  mass. Conditioning on a noisy regressor pulls the expected \(m_{\max}\) at the
  top of the mass range toward the mean, lowering \(\Delta\).
- **E2, sibling correlation.** When \(m_{\rm lo}\) is high, \(N_{\rm obs}\) is
  drawn from the same upper tail that produced \(m_{\max}\). A cluster with an
  unusually low \(m_{\max}\) also has a low \(N_{\rm obs}\), hence a low
  inferred mass, which moves the point *along* the relation and raises
  \(\Delta\).

E1 wins. The net correction **raises** \(\Delta\), from 0.079 to 0.171, so the
circularity works *against* the signal: the published deficit is, if anything, a
lower bound. The pre-registered E2 diagnostic — does the per-cluster shift grow
with the counting threshold? — finds nothing: Spearman
\(\rho(\Delta u_i, m_{{\rm lo},i})=-0.14\) (\(p=0.34\), \(n=51\)) for the
estimator-only comparison, and \(-0.21\) (\(p=0.14\)) at fixed bandwidth. There
is no threshold trend; the shift is a global attenuation.

This is the opposite of the direction asserted in the condensed context, which
anticipated that the circularity would make \(M_{\rm ecl}\) "too large for the
observed \(m_{\max}\)". Analytically it need not: for a steep mass function a
count-limited estimator *under*-estimates the mass of a cluster whose
\(m_{\max}\) happens to be low, which is E2, but the dominant effect at fixed
\(M_{\rm ecl}\) is the regression dilution of E1. The measurement, not the
intuition, decides, and it says the sign is favourable.

## 4. Decomposition: how much is the estimator, how much is the error model?

M1 changes two things at once — the conditioning variable (true mass →
inferred mass) and the kernel bandwidth (0.249 → per-cluster
\(\sigma_{\log M}\)). Separating them is a post-hoc diagnostic (§9, A3), but it
is the honest way to attribute the correction:

| model | conditioning | bandwidth | \(\Delta\) | \(f_{\rm explained}\) |
|---|---|---|---|---|
| M0 baseline (published) | \(M_{\rm ecl}\) | 0.249 fixed | 0.079 | — |
| M0′ heteroscedastic | \(M_{\rm ecl}\) | \(\sigma_i\) | 0.142 | 0.15 |
| **M1w** estimator only | \(M_{\rm inf}\) | 0.249 fixed | **0.098** | **0.04** |
| **M1** both (decisive) | \(M_{\rm inf}\) | \(\sigma_i\) | **0.171** | **0.22** |

The circularity *per se* — conditioning the model on the same count-based
variable the observer used — is worth \(\Delta:0.079\to0.098\), **4% of the
deficit**. Most of M1's rise (0.079 → 0.142) is the per-cluster bandwidth:
W13's error recipe gives \(\sigma\approx0.30\) dex, so the published test was
under-smoothing the mass errors, and correcting that pulls \(u\) toward 0.5
mechanically. That is a real weakness of the published test, but it is a
measurement-error correction, not circularity. Either way the conclusion does
not move: the most generous accounting reaches 0.171, and the pre-registered
threshold is 0.434.

The corresponding \(m_{\max}\) statement: the observed/predicted median ratio at
\(M_{\rm ecl}>10^3\) rises from 0.46 in the published binning (0.48 with the
weighted median used here) to 0.51, i.e. the deficit goes from 0.34 to 0.29 dex.
A factor 2.1 remains.

## 5. Calibration: the null of the published statistic is not 0.5 either

The published test is not calibrated once \(M_{\rm ecl}\) is derived, and the
size of that miscalibration is itself a result. Generating \(m_{\max}\) under
H0 + the W13 estimator, with each cluster's own census limits, and evaluating
the *published* statistic gives

| statistic | null 5% | median | 95% | observed |
|---|---|---|---|---|
| published \(\Delta_{\rm base}\) | 0.315 | **0.427** | 0.551 | **0.079** |
| M0′ \(\Delta\) | 0.365 | 0.478 | 0.590 | 0.142 |
| corrected \(\Delta_{\rm corr}\) | 0.388 | **0.487** | 0.613 | **0.171** |

So the circularity displaces the null of the published statistic downward by
0.073, from 0.5 to 0.427 — it manufactures about 17% of the deficit even when
the model is true. The observed 0.079 is still far outside that null
(\(P<2.5\times10^{-5}\) with 40 000 replicates; no replicate reached it). The
corrected statistic's null is centred near 0.5 as it must be, which validates
the M1 implementation.

Power: injecting the observed deficit (all \(m_{\max}\) multiplied by 0.46) into
the same machinery gives a null of 0.043 \([0.023,0.076]\); the published test
detects it at 5% with power 1.00. The test is not blind to the effect it is
being asked about.

## 6. Diagnostics (all pre-registered)

| split | \(n\) | \(\Delta_{\rm M0}\) | \(\Delta_{\rm M1}\) |
|---|---|---|---|
| estimator branch | 51 | 0.078 | 0.151 |
| literature branch | 4 | 0.140 | 0.212 |
| `low_error` flag | 28 | 0.096 | 0.170 |
| no `low_error` flag | 27 | 0.075 | 0.175 |

The correction is uniform: +0.07 to +0.09 in every split, no subgroup where it
does the work. At \(M_{\rm ecl}>300\) the same thing happens
(0.124 → 0.220), so the correction does not create a deficit where there was
none — it raises \(\Delta\) everywhere, which is what attenuation does.

IMF systematics (inference and truth both switched to the same convention):

| convention | \(\Delta_{\rm M0}\) | \(\Delta_{\rm M1}\) | \(f_{\rm explained}\) |
|---|---|---|---|
| `kroupa2002` (adopted) | 0.079 | 0.171 | 0.22 |
| `kroupa2001` | 0.057 | 0.131 | 0.17 |
| `kroupa2002_m0.1` | 0.074 | 0.158 | 0.20 |
| `salpeter` | 0.127 | 0.225 | 0.26 |

Every convention stays below the 0.25 "cannot explain" bound; the upper end of
the salpeter bootstrap interval is 0.265, still far from 0.434.

**Mismatch diagnostic (not a test of H1).** If the truth is a different IMF from
the one inside the estimator, the estimator is biased. Generating the cloud with
`kroupa2001_4seg` (top-light above \(1\,M_\odot\)) and analysing with
`kroupa2002` gives \(\Delta_{\rm M0}=0.405\) and \(\Delta_{\rm M1}=0.319\). So a
wrong IMF inside the estimator can manufacture a deficit of 0.1–0.3 in \(\Delta\)
— larger than the circularity, and a reminder that the IMF convention is the
dominant systematic here. But it is a different question: Gate 2 already bounds
the *published* convention range at 0.17 dex, and this diagnostic varies the
truth IMF, not the convention used to interpret the same data. It is reported as
a bound on estimator systematics and is not evidence for or against optimal
sampling (that is task 3).

## 7. What this licenses

- The accepted test is not an artefact of conditioning on a derived mass. The
  circularity accounts for at most 22% of the deficit (4% if one isolates the
  estimator from the error model), and the corrected statistic rejects
  uniformity at \(p=3\times10^{-4}\).
- The sign is favourable: the circularity pushes \(\Delta\) *up*, so the
  published deficit is a lower bound on the true one.
- The published test *is* somewhat miscalibrated — its null is 0.427, not 0.5 —
  and that miscalibration should be quoted whenever the \(p\)-value is quoted.
  It does not change the qualitative conclusion.
- Combined with Gate 3 (detection thresholds cannot explain it; Bayes factor
  \(\le0.05\), prior-predictive \(\Delta\ge0.50\)), both selection-adjacent
  explanations available to this essay are now excluded. The high-mass deficit
  is a property of the data–IMF comparison, not of how clusters were selected or
  how their masses were inferred.

### What it does not license

- It does not test optimal or sorted sampling. M2 is a mismatch bound; the
  sampling law is task 3.
- It does not say \(M_{\rm ecl}\) is unbiased. Both branches are biased; the
  question was only how much of the *deficit* they can manufacture.
- It says nothing about age (task 5) or the LEGUS/\(H\alpha\) sample (task 6).
- It must not be used to re-attribute a Gate 3 result: Gate 3 tested detection
  thresholds, Gate 4 tests the estimator. They are independent routes and both
  come back negative.

## 8. Caveats

1. **Branch assignment uses the same data it validates.** A cluster is called
   "estimator" because its tabulated mass matches eq. (1). That is a
   self-consistency check, not an independent measurement; a systematically
   wrong IMF would pass it. The 0.15 dex tolerance is a judgement call, fixed
   before the test, and the ten failures are individually explainable.
2. **The literature branch is heterogeneous.** Twenty-three clusters keep their
   tabulated mass with no census; four of them are in the decisive bin. They are
   left on M0′ in M1, which is the conservative choice (it does not let the
   correction act where it cannot be justified), but it means M1 is not a
   uniform treatment.
3. **The per-cluster error recipe is W13's, not a posterior.** The factor-2
   binary and 50% contamination bounds are crude; they set the scale of
   \(\sigma_{\log M}\) (0.30 dex) and therefore most of the M1 rise. A smaller
   error would move M1 toward M1w and make the circularity even less important.
4. **The recovery null is analytic, not a second cloud.** It draws \(m_{\max}\)
   from the estimator's own weighted conditional and re-evaluates the kernels.
   That is exact for the statistic under H0 + estimator, but it inherits the
   finite cloud (5×10⁵ clusters) and the kernel approximation. It does not
   simulate the census noise of \(N_{\rm obs}\) independently of \(m_{\max}\);
   it uses the observed census limits, which is the relevant conditioning.
5. **\(\Delta\) is bandwidth-sensitive.** The gate-2 robustness table already
   shows median \(u\) moving from 0.170 (bw 0.15) to 0.324 (bw 0.35). The
   decomposition in §4 is the guard: the estimator-only number (0.098) does not
   depend on that choice, and the verdict holds at both ends.

## 9. Reproduce

```bash
.venv/bin/python coding/gate4/counts.py            # census parser      (~1 s)
.venv/bin/python coding/gate4/estimator.py         # branch assignment  (~2 s)
.venv/bin/python coding/gate4/gate4_cloud.py       # 5 clouds w/ counts (~95 s)
.venv/bin/python coding/gate4/gate4_pit.py         # M0/M0'/M1/M2       (~20 s)
.venv/bin/python coding/gate4/gate4_recovery.py    # nulls + power      (~45 s)
.venv/bin/python coding/gate4/fig_circularity.py   # figure 5           (~3 s)
```

`gate4_cloud.py` asserts that the regenerated `(mass, m_max)` are bit-identical
to `results/cache/rs_cloud_<variant>.npz` (same seed 20261110, same chunking),
so the new count arrays cannot silently diverge from the clouds the accepted
test used.

| file | contents |
|---|---|
| `results/gate4/counts_parsed.csv` | every census string, parsed |
| `results/gate4/estimator_validation.csv` | per-cluster \(M_{\rm implied}\), ratio, branch, \(\sigma_{\log M}\) |
| `results/gate4/pit_circularity.csv` | \(\Delta\), KS, \(f\) per (truth, inference, model) |
| `results/gate4/pit_per_cluster.csv` | per-cluster \(u\) under M0, M0′, M1, M1w, predicted \(m_{\max}\) |
| `results/gate4/recovery.csv` | null percentiles, observed values, power |
| `results/gate4/recovery_null.npz` | raw null replicates |
| `results/gate4/delta_null.csv` | bootstrap intervals for M1 |
| `figures/fig5_circularity.pdf` | figure 5 |
