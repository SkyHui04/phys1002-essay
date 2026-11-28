# Gate 4 pre-registration — the \(M_{\rm ecl}\) circularity

*Written 2026-11-24, after the census parser and the estimator check (§3), and
**before** any estimator-consistent PIT, null distribution or mismatch
diagnostic was computed. Any change after this point is logged in §9 with a
reason. This file is the contract; `contexts/2-gate4-circularity.md` reports
against it.*

## 1. Question

The accepted test conditions on \(M_{\rm ecl}\), which for most clusters is not
measured but **derived** from a published star count and a canonical IMF. The
Monte-Carlo null \(F(m_{\max}\mid M_{\rm ecl})\) is built with \(M_{\rm ecl}\)
equal to the **true** cluster mass. Data and model therefore condition on
different variables.

> How much of the high-mass deficit — median \(u=0.079\), observed/predicted
> median \(m_{\max}=0.46\), at \(M_{\rm ecl}>10^{3}\,M_\odot\), \(n=55\) —
> survives when the Weidner+2013 estimator is applied to the model as well as to
> the data?

This is remaining task 2 of `contexts/0-condensed-context.md` §4. It is the only
*selection-adjacent* explanation left after Gate 3, which excluded a monotone
\(m_{\max}\) detection threshold (Bayes factor \(\le0.05\), prior-predictive
bound \(\Delta\ge0.50\)).

## 2. The estimator, and the two mechanisms it creates

W13 §2 and Appendix A: for a cluster with \(N_{\rm obs}\) stars counted above
\(m_{\rm lo}\) (or in \([m_{\rm lo},m_{\rm hi}]\)),

\[
M_{\rm ecl}=c_v(m_{\rm lo},m_{\rm hi})\,N_{\rm obs},\qquad
c_v=\frac{\langle m\rangle_v}{\Phi_v(m_{\rm hi})-\Phi_v(m_{\rm lo})},
\tag{1}
\]

and, for the two rows that quote a stellar **mass** above a limit,

\[
M_{\rm ecl}=M_{\rm obs}(>m_{\rm lo})\,/\,f_{{\rm mass},v}(m_{\rm lo},m_{\rm hi}).
\tag{2}
\]

Two distinct effects follow, and they do **not** have the same sign. This is
stated before measuring either.

**E1 — noisy conditioning variable (attenuation).** \(M_{\rm ecl,inferred}\) is
a noisy proxy for the true mass. Conditioning on a noisy regressor attenuates
the \(m_{\max}\)–\(M\) relation, pulling the expected \(m_{\max}\) at the top of
the mass range toward the mean, i.e. **lowering** \(\Delta\).

**E2 — the count is the response's sibling (selection on the response).** When
\(m_{\rm lo}\) is high (\(N(>4)\), \(N(>10)\)), \(N_{\rm obs}\) is drawn from the
same upper tail that produced \(m_{\max}\). A cluster with an unusually low
\(m_{\max}\) for its true mass also has a low \(N_{\rm obs}\), hence a low
inferred \(M_{\rm ecl}\): the point moves *along* the relation, which
**raises** \(\Delta\).

The sign of the net correction is therefore an empirical output, not a
prediction. The pre-registered criteria below test magnitude only. If the net
correction raises \(\Delta\), the circularity works *against* the signal and the
observed deficit is a lower bound — that outcome must be reported as such, not
as a null result.

## 3. Census and estimator check (done before this file was written)

`coding/gate4/counts.py` classifies all 112 distinct census strings in
`data/weidner2013_table4.csv: n_stars_raw`; 0 unparsed. Grammar: `N > lo`,
`N >= lo M_`, `N +- e > lo`, `N > lo / M > lo2`, `N (lo - hi)`,
`N +- e (lo - hi)`, `MASS M_ > lo`, `A - B > lo`, `-`.

`coding/gate4/estimator.py` reconstructs \(M_{\rm ecl}\) from eq. (1)–(2) and
applies the branch rule fixed here:

> **estimator branch** if the census exists and
> \(|\log_{10}(M_{\rm implied}/M_{\rm tabulated})|\le0.15\) dex; otherwise
> **literature branch**.

Result of that check (already run, `results/gate4/estimator_validation.csv`):
114 of 127 clusters have a census; 104 (91%) reproduce \(M_{\rm ecl}\) within
0.15 dex; 104 clusters are on the estimator branch and 23 on the literature
branch. In the \(M_{\rm ecl}>10^{3}\) bin: **51 estimator, 4 literature**.
The ten failures are named in the CSV; all have the signature of a literature
mass (large tabulated errors, e.g. \(400\pm350\)) or a census that cannot be
the source of the tabulated value (e.g. NGC 637 quotes a mass, not a count).
The 0.15 dex tolerance is 3× the largest rounding-plus-convention discrepancy
seen in the spot checks.

## 4. Models

**M0 (baseline, unchanged).** \(u_i=F_{\rm cloud}(m_{\max,i}\mid M_{{\rm ecl},i})\),
Gaussian kernel in \(\log M\), bandwidth 0.249 dex, cloud \(M\) = true mass.
This is `coding/gate2/pit_test.py`; \(\Delta_{\rm base}=0.079\).

**M0′ (heteroscedastic).** Same, but the kernel bandwidth is per cluster,
\(\sigma_i\), from W13's own error recipe (§2): the census error combined with
50% membership contamination (lower limit) and "all stars unresolved binaries"
(upper limit),

\[
M_{{\rm lo},i}=\tfrac12\,(M_{{\rm inf},i}-c_i\sigma_{N,i}),\qquad
M_{{\rm hi},i}=2\,(M_{{\rm inf},i}+c_i\sigma_{N,i}),
\]
\[
\sigma_i=\tfrac12\big(\log_{10}M_{{\rm hi},i}-\log_{10}M_{{\rm lo},i}\big).
\tag{3}
\]

For literature-branch clusters \(\sigma_i\) comes from the tabulated
asymmetric errors, with 0.30 dex as the fallback when none is quoted.

**M1 (estimator-consistent, the decisive model).** For each estimator-branch
cluster \(i\), the model's inferred mass is built from the **simulated** star
list with that cluster's own census limits,

\[
M_{{\rm inf},ij}=c_{v}(m_{{\rm lo},i},m_{{\rm hi},i})\,
\big[N_j(>m_{{\rm lo},i})-N_j(>m_{{\rm hi},i})\big],
\tag{4}
\]

(or the mass analogue of eq. 2), and

\[
u_i^{\rm corr}=F_{\rm cloud}\big(m_{\max,i}\mid M_{\rm inf}=M_{{\rm ecl},i};\sigma_i\big),
\tag{5}
\]

i.e. condition on the same variable the observer conditioned on. Clusters on the
literature branch keep the M0′ conditioning, because their tabulated mass is not
a function of the observed census.

**M2 (mismatch diagnostic, labelled diagnostic).** Generate the cloud under a
different IMF from the one used inside the estimator, and measure \(\Delta\).
Truths: `kroupa2001_4seg` (top-light above \(1\,M_\odot\)) and
`kroupa2002_m0.1` (mass range 0.1–150 instead of 0.01–150); inference always
`kroupa2002`. This bounds how much deficit a *wrong IMF inside the estimator*
can manufacture. It is **not** a test of H1: optimal sampling is a different
sampling law (task 3), and this gate cannot speak to it.

## 5. Primary statistic and decision rules

\[
\Delta={\rm median}\big(u\mid M_{{\rm ecl,tot}}>10^{3}\,M_\odot\big),\qquad n=55,
\]

with \(M_{{\rm ecl,tot}}\) the **tabulated** mass, so the bin is identical to
Gates 2–3 and \(\Delta_{\rm base}=0.079\). Under M0 with 55 clusters,
\(\Delta\) has median 0.5 and sd 0.067 (to be confirmed by the recovery run).

Explained fraction:

\[
f_{\rm explained}=\frac{\Delta_{\rm corr}-\Delta_{\rm base}}{0.5-\Delta_{\rm base}}.
\tag{6}
\]

| outcome | criterion |
|---|---|
| **circularity explains the deficit** | \(\Delta_{\rm corr}\ge0.434\) (= \(0.5-1\,{\rm sd}\)) **and** KS \(p(u^{\rm corr})>0.05\) |
| **circularity cannot explain it** | \(\Delta_{\rm corr}\le0.25\) (recovers \(\le40\%\) of the 0.421 deficit) **and** the recovery-calibrated 95% interval of \(\Delta_{\rm corr}\) excludes 0.434 |
| **degenerate** | otherwise: publish \(f_{\rm explained}\) with its interval, no verdict |

All three are permitted outcomes and must be stated as such in the abstract.
\(f_{\rm explained}\) is reported for every IMF variant whether or not a verdict
is reached.

## 6. Pre-registered diagnostics (not part of the verdict)

1. Per-cluster shift \(u_i^{\rm corr}-u_i^{\rm base}\) against \(m_{{\rm lo},i}\).
   E2 predicts the shift grows with the counting threshold; E1 does not.
2. Split by branch and by W13's `low_error` flag.
3. \(\Delta_{\rm corr}\) at \(M_{\rm ecl}>300\) as well as \(>10^{3}\): where the
   deficit is absent the correction must not create one.
4. All four primary IMF conventions (`kroupa2002` adopted; `kroupa2001`,
   `kroupa2002_m0.1`, `salpeter` as systematics).
5. Recovery: synthetic catalogues generated from the same cloud with the
   observed census mix, analysed by the identical pipeline. Required: the H0
   \(\Delta\) 5/50/95 percentiles bracket 0.5, and an injected top-light truth is
   recovered with the expected sign and magnitude.
6. Seeds fixed: cloud seed 20261110, identical to `gate2/baseline.py`, and the
   regenerated `(mass, mmax)` must match `results/cache/rs_cloud_*.npz` exactly.
   This is asserted by `coding/gate4/gate4_cloud.py`.

## 7. What this gate cannot license

- It cannot test H1 (optimal/sorted sampling) through the circularity. M2 is a
  mismatch bound, not a model comparison.
- It cannot say \(M_{\rm ecl}\) is unbiased. Both branches are biased; the
  question is only how much of the *deficit* they can manufacture.
- It says nothing about age (task 5) or about the LEGUS/\(H\alpha\) sample
  (task 6).
- A positive Gate 3 result must not be re-attributed to the circularity: Gate 3
  tested detection thresholds, this gate tests the estimator. They are
  independent routes.

## 8. Files

| file | role |
|---|---|
| `coding/gate4/counts.py` | census parser → `results/gate4/counts_parsed.csv` |
| `coding/gate4/estimator.py` | eq. (1)–(3), branch rule → `estimator_validation.csv` |
| `coding/gate4/gate4_cloud.py` | cloud + census counts → `results/cache/rs_counts_*.npz` |
| `coding/gate4/gate4_pit.py` | M0, M0′, M1, M2 → `results/gate4/pit_circularity.csv` |
| `coding/gate4/gate4_recovery.py` | calibration + power → `results/gate4/recovery.csv` |
| `coding/gate4/fig_circularity.py` | `figures/fig5_circularity` |

## 9. Amendments

**A1 — 2026-11-24, after the recovery run. §6.5 refers to the corrected statistic.**
§6.5 asked that "the H0 Δ 5/50/95 percentiles bracket 0.5" without saying which
Δ. Both were computed. The corrected statistic brackets 0.5 as required:
\([0.388,0.487,0.613]\). The *published* statistic does not: its null is
\([0.315,0.427,0.551]\). That offset is not a calibration failure to be fixed —
it is the quantity the gate is measuring (the circularity displaces the null of
the published test downward by 0.073). The requirement is therefore read as
applying to the corrected statistic, and the published null is reported as a
result. No decision rule changes.

**A2 — 2026-11-24, code correction, no protocol change.**
The first implementation of `gate4_recovery.py` drew the \(m_{\max}\) quantiles
with bandwidth \(\sigma_i\) and evaluated the corrected CDF with the global
0.249 dex, which biased the corrected null low by ~0.05 (median 0.446 instead of
0.487). Drawing and evaluating now use the same bandwidth within each model.
No number in this memo predates the fix; the bug never entered a verdict.

**A3 — 2026-11-24, post-hoc diagnostic, labelled as such.**
M1 varies the conditioning variable and the bandwidth together, so the
attribution "how much is the estimator" is not identified by M1 alone. Added
`M1_fixed_bw` (estimator conditioning, global bandwidth) and report the
decomposition in §4 of the memo. This is a diagnostic; the pre-registered
decisive model and the decision rules are unchanged, and the verdict holds for
every member of the family (Δ = 0.098–0.171, all ≤ 0.25).

