#!/usr/bin/env python3
"""
Gate 3, step 6 (also remaining task 4): injection--recovery and calibration.

Three questions, in order of importance:

1. **Calibration.** If H0 (random sampling) were true, what would the fitted
   a_m look like? We generate catalogues from a = 0 and refit. The real-data
   value is then placed in that distribution, which is a parametric bootstrap
   p-value rather than a claim read off a single fit.
2. **Power.** When a physical threshold (a_m > 0) is present, is it recovered
   with a decisive Bayes factor? If not, the real-data null result would be
   vacuous.
3. **Attenuation.** When anti-selection (a_m < 0) is present, is its magnitude
   recovered? The magnitude is expected to be weakly identified because a0 and
   a_m trade off once selection saturates at the low-mass end; the *sign*
   should survive.

Simulation: draw M_ecl from xi(M) ~ M^-2, draw m_max | M_ecl from the cached
random-sampling cloud, accept with P_sel. That is exactly the generative model
the likelihood assumes.

Outputs
-------
results/gate3/selection_recovery.csv     scenario summaries
results/gate3/selection_null_am.npz      null replicates, for the figure/memo
"""

from __future__ import annotations

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import _paths  # noqa: F401,E402  (puts coding/core on sys.path)

import csv

import numpy as np

import gate3_fit as F
import pit_core
import selection as S

SEED = 20261118
N_CLUSTERS = 127
N_NULL = 20
N_PHYS = 5
N_ANTI = 3
TAU = 1.0


def simulate(grid, c, n, rng, age, dist):
    """Draw n clusters from the selected distribution (rejection sampling)."""
    xi = grid.xi("m2")
    out = []
    n_acc = 0
    while n_acc < n:
        k = max(4 * (n - n_acc), 128)
        Mbin = rng.choice(len(grid.logM), size=k, p=xi)
        M = grid.logM[Mbin]
        u = rng.random(k)
        logm = np.array([np.interp(u[i], grid.cdf[Mbin[i]], grid.logm)
                         for i in range(k)])
        t = rng.choice(age, size=k)
        d = rng.choice(dist, size=k)
        logits = S.lin(c, S.z("m", logm), S.z("M", M), S.z("t", t), S.z("d", d))
        keep = rng.random(k) < 1.0 / (1.0 + np.exp(-logits))
        out.append((M[keep], logm[keep], t[keep], d[keep]))
        n_acc += int(keep.sum())
    M = np.concatenate([o[0] for o in out])[:n]
    mm = np.concatenate([o[1] for o in out])[:n]
    t = np.concatenate([o[2] for o in out])[:n]
    d = np.concatenate([o[3] for o in out])[:n]
    return S.Data(10.0 ** M, 10.0 ** mm, t, d)


def fit_once(d, model, rng):
    """Return (am quantiles, Laplace BF vs M0, predictive Delta)."""
    grid = S.CloudGrid()
    lik = S.SelectionLikelihood(d, grid, model=model)
    prior = S.Prior(model=model, tau=TAU)
    theta_map, lp_map = F.map_estimate(lik, prior, rng)
    chain, _ = F.run_emcee(lik, prior, theta_map, rng, nstep=800, nburn=250)
    lnz, _ = F.laplace_evidence(lik, prior, theta_map, lp_map)
    bf = float(np.exp(lnz - lik.loglike(np.zeros(len(lik.coeffs)))))

    j = lik.coeffs.index("am")
    q = np.percentile(chain[:, j], [16, 50, 84])
    hi = np.where(d.m_ecl > 1e3)[0]
    delta = (float(np.median([S.delta_predictive(lik, a, subset=hi,
                                                 u_grid=F.U_GRID)[0]
                              for a in chain[::20]])) if hi.size else np.nan)
    return q, bf, delta, float(np.mean(chain[:, j] > 0))


def main():
    rng = np.random.default_rng(SEED)
    grid = S.CloudGrid()
    real = S.Data.weidner2013()
    age = real.age
    dist = np.where(np.isfinite(real.distance), real.distance, 1.0)

    rows = []
    null_am = []

    # ---- 1. calibration under H0 ---------------------------------------- #
    print(f"calibration: {N_NULL} random-sampling catalogues (a = 0)")
    for k in range(N_NULL):
        d = simulate(grid, dict(a0=0.0, am=0.0), N_CLUSTERS, rng, age, dist)
        q, bf, _, ppos = fit_once(d, "M1", rng)
        null_am.append(q[1])
        print(f"  rep {k+1:2d}: am = {q[1]:+.2f} [{q[0]:+.2f},{q[2]:+.2f}]  "
              f"P(am>0)={ppos:.2f}  BF={bf:.2g}")
    qn = np.percentile(null_am, [5, 50, 95])
    print(f"  null am: 5/50/95 = {qn[0]:+.2f} {qn[1]:+.2f} {qn[2]:+.2f}")
    rows.append(dict(scenario="null (a=0)", model="M1", n_rep=N_NULL,
                     am_true=0.0, am_median=round(float(qn[1]), 3),
                     am_p05=round(float(qn[0]), 3), am_p95=round(float(qn[2]), 3),
                     frac_sign_correct=round(float(np.mean(np.array(null_am) > 0)), 2),
                     bf_median="",
                     delta_recovered="", delta_truth=""))

    # ---- 2. power for a physical threshold ------------------------------ #
    print(f"\npower: {N_PHYS} catalogues with a_m = +1.5")
    for k in range(N_PHYS):
        c = dict(a0=-0.5, am=1.5)
        d = simulate(grid, c, N_CLUSTERS, rng, age, dist)
        q, bf, delta, ppos = fit_once(d, "M1", rng)
        rows.append(dict(scenario="physical threshold", model="M1", n_rep=N_PHYS,
                         am_true=1.5, am_median=round(float(q[1]), 3),
                         am_p05=round(float(q[0]), 3), am_p95=round(float(q[2]), 3),
                         frac_sign_correct=round(ppos, 2), bf_median=round(bf, 3),
                         delta_recovered=round(delta, 3), delta_truth=""))
        print(f"  rep {k+1}: am = {q[1]:+.2f} [{q[0]:+.2f},{q[2]:+.2f}]  BF={bf:.2g}")

    # ---- 3. attenuation of anti-selection ------------------------------- #
    print(f"\nattenuation: {N_ANTI} catalogues with a_m = -1.5")
    for k in range(N_ANTI):
        c = dict(a0=-0.5, am=-1.5)
        d = simulate(grid, c, N_CLUSTERS, rng, age, dist)
        q, bf, delta, ppos = fit_once(d, "M1", rng)
        rows.append(dict(scenario="anti-selection", model="M1", n_rep=N_ANTI,
                         am_true=-1.5, am_median=round(float(q[1]), 3),
                         am_p05=round(float(q[0]), 3), am_p95=round(float(q[2]), 3),
                         frac_sign_correct=round(1 - ppos, 2), bf_median=round(bf, 3),
                         delta_recovered=round(delta, 3), delta_truth=""))
        print(f"  rep {k+1}: am = {q[1]:+.2f} [{q[0]:+.2f},{q[2]:+.2f}]  BF={bf:.2g}")

    with open(pit_core.GATE3 / "selection_recovery.csv", "w", newline="") as f:
        wr = csv.DictWriter(f, fieldnames=list(rows[0]))
        wr.writeheader()
        wr.writerows(rows)
    np.savez_compressed(pit_core.GATE3 / "selection_null_am.npz",
                        am=np.array(null_am))
    print(f"\nwrote {pit_core.GATE3/'selection_recovery.csv'}")


if __name__ == "__main__":
    main()
