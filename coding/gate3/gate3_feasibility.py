#!/usr/bin/env python3
"""
Gate 3, step 3: how far can a *plausible* selection function move the deficit?

No data are fitted here. We draw selection coefficients from the
pre-registered prior and ask what median u the resulting selection function
would predict for the 55 clusters with M_ecl > 1e3. This bounds what selection
could possibly explain before any posterior is computed, and it is therefore
immune to the usual objection that a flexible function can be tuned to fit.

Outputs
-------
results/gate3/selection_feasibility.csv   prior-predictive quantiles per tau, model
results/gate3/selection_prior_draws.npz    raw draws, for the figure
"""

from __future__ import annotations

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import _paths  # noqa: F401,E402  (puts coding/core on sys.path)

import csv

import numpy as np

import pit_core
import selection as S

N_DRAW = 4000
SEED = 20261118
TAUS = (0.5, 1.0, 2.0)
MODELS = ("M1", "M2", "M3")
U_GRID = np.linspace(1e-4, 1 - 1e-4, 401)


def main():
    d = S.Data.weidner2013()
    grid = S.CloudGrid()
    hi = np.where(d.m_ecl > 1e3)[0]
    u_obs = float(np.median(grid.cond_cdf(d.logM[hi], d.logm[hi])))
    print(f"observed Delta = {u_obs:.4f} over {len(hi)} clusters with "
          f"M_ecl > 1e3\n")

    rng = np.random.default_rng(SEED)
    rows, store = [], {}

    for tau in TAUS:
        for model in MODELS:
            lik = S.SelectionLikelihood(d, grid, model=model)
            prior = S.Prior(model=model, tau=tau)
            a = prior.sample(rng, N_DRAW)
            det, noisy = np.empty(N_DRAW), np.empty(N_DRAW)
            for k in range(N_DRAW):
                det[k] = S.delta_predictive(lik, a[k], subset=hi, u_grid=U_GRID)[0]
                noisy[k] = S.delta_predictive(lik, a[k], rng=rng, subset=hi,
                                              u_grid=U_GRID, n_draw=1)[0]
            store[f"{model}_tau{tau}"] = det
            q = np.percentile(det, [5, 50, 95])
            qn = np.percentile(noisy, [5, 50, 95])
            phys = S.physical_mask(a, model, lik=lik, monotone=False)
            thr = S.physical_mask(a, model, lik=lik, monotone=True)
            det_ph, det_thr = det[phys], det[thr]
            qp = np.percentile(det_ph, [5, 50, 95]) if det_ph.size else [np.nan] * 3
            marg = S.slope_margin(lik, a)
            expl = det <= u_obs
            inv = float(np.mean(marg[expl] < 0)) if expl.any() else float("nan")
            rows.append(dict(
                model=model, tau=tau, n_draw=N_DRAW,
                det_q05=round(q[0], 3), det_q50=round(q[1], 3),
                det_q95=round(q[2], 3),
                pred_q05=round(qn[0], 3), pred_q50=round(qn[1], 3),
                pred_q95=round(qn[2], 3),
                frac_below_obs=round(float(np.mean(expl)), 4),
                frac_physical=round(float(phys.mean()), 3),
                phys_q05=round(float(qp[0]), 3), phys_q50=round(float(qp[1]), 3),
                phys_q95=round(float(qp[2]), 3),
                phys_frac_below_obs=round(float(np.mean(det_ph <= u_obs)), 4)
                if det_ph.size else float("nan"),
                frac_explaining_with_inverted_slope=round(inv, 3),
                thr_frac_prior=round(float(thr.mean()), 4),
                thr_q05=round(float(np.percentile(det_thr, 5)), 3) if det_thr.size else float("nan"),
                thr_q50=round(float(np.percentile(det_thr, 50)), 3) if det_thr.size else float("nan"),
                thr_q95=round(float(np.percentile(det_thr, 95)), 3) if det_thr.size else float("nan"),
                thr_frac_below_obs=round(float(np.mean(det_thr <= u_obs)), 4) if det_thr.size else float("nan"),
            ))
            print(f"  {model} tau={tau:<4} expected Delta "
                  f"[5,50,95] = {q[0]:.2f} {q[1]:.2f} {q[2]:.2f}   "
                  f"P(Delta <= obs) = {np.mean(det <= u_obs):.3f}")
            print(f"            monotone-threshold subset ({thr.mean():.2%}): "
                  + (f"Delta 5/50/95 = {rows[-1]['thr_q05']:.2f} "
                     f"{rows[-1]['thr_q50']:.2f} {rows[-1]['thr_q95']:.2f}  "
                     f"P(Delta <= obs) = {rows[-1]['thr_frac_below_obs']:.3f}"
                     if thr.any() else "empty in this many draws"))

    with open(pit_core.GATE3 / "selection_feasibility.csv", "w", newline="") as f:
        wr = csv.DictWriter(f, fieldnames=list(rows[0]))
        wr.writeheader()
        wr.writerows(rows)
    np.savez_compressed(pit_core.GATE3 / "selection_prior_draws.npz",
                        delta_obs=u_obs, **store)
    print(f"\nwrote {pit_core.GATE3/'selection_feasibility.csv'}")


if __name__ == "__main__":
    main()
