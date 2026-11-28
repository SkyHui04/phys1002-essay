#!/usr/bin/env python3
"""
Gate 3: posterior predictive check across cluster mass.

Absorbing the high-mass deficit is easy if the selection function is allowed to
distort the whole mass range. The honest question is whether the fitted
selection function also keeps the low-mass agreement that the paper relies on
(below 100 Msun, random sampling works).

For each mass bin we compare the observed median u with the distribution
predicted by the fitted model, using the observed cluster masses and limiting
the prediction to the clusters in that bin.

Outputs
-------
results/gate3/selection_ppcheck.csv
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

EDGES = [7, 50, 100, 1e3, 1e4, 3e5]
TAU = 1.0
U_GRID = np.linspace(1e-4, 1 - 1e-4, 401)


def main():
    d = S.Data.weidner2013()
    grid = S.CloudGrid()
    u_obs = grid.cond_cdf(d.logM, d.logm)
    chain = np.load(pit_core.GATE3 / "selection_chain.npz")

    rng = np.random.default_rng(20261118)
    rows = []
    for lo, hi in zip(EDGES[:-1], EDGES[1:]):
        idx = np.where((d.m_ecl >= lo) & (d.m_ecl < hi))[0]
        if len(idx) < 4:
            continue
        obs = float(np.median(u_obs[idx]))

        line = f"  {lo:>8.0f} - {hi:>8.0f}  n={len(idx):3d}  obs={obs:.3f}"
        for model, tag in (("M1", "M1"), ("M2", "M2")):
            c = chain[f"{model}_tau{TAU}"]
            lik = S.SelectionLikelihood(d, grid, model=model)
            # draw one u per cluster per posterior sample: this matches the
            # sampling noise of an observed median over n clusters, which the
            # deterministic per-cluster median would omit
            pred = np.array([S.delta_predictive(lik, a, rng=rng, subset=idx,
                                                u_grid=U_GRID, n_draw=1)[0]
                             for a in c[::20]])
            q16, q50, q84 = np.percentile(pred, [16, 50, 84])
            line += f"   {tag}: {q50:.2f} [{q16:.2f},{q84:.2f}]"
            rows.append(dict(bin_lo=lo, bin_hi=hi, n=len(idx), model=model,
                             observed=round(obs, 3), pred_q16=round(float(q16), 3),
                             pred_q50=round(float(q50), 3),
                             pred_q84=round(float(q84), 3),
                             inside=bool(q16 <= obs <= q84)))
        print(line)

    with open(pit_core.GATE3 / "selection_ppcheck.csv", "w", newline="") as f:
        wr = csv.DictWriter(f, fieldnames=list(rows[0]))
        wr.writeheader()
        wr.writerows(rows)
    print(f"\nwrote {pit_core.GATE3/'selection_ppcheck.csv'}")


if __name__ == "__main__":
    main()
