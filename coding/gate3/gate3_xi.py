#!/usr/bin/env python3
"""
Gate 3: is the conclusion sensitive to the assumed cluster mass function?

The likelihood needs xi(M), the *parent* cluster mass function, to normalise the
selection integral. It is not measured. Three choices are compared:

  m2         xi ~ M^-2, i.e. W13's xi(N) ~ N^-2 with M proportional to N
             (the primary choice)
  flat       xi flat in log M
  empirical  KDE of the 127 observed masses (biased by selection, included as a
             worst case rather than a defensible prior)

Note that the prior-predictive bound in gate3_feasibility.py is *independent* of
xi, because Delta conditions on the observed cluster masses. Only the fitted
posterior can move.

Outputs
-------
results/gate3/selection_xi.csv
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

TAU = 1.0
SEED = 20261118


def main():
    rng = np.random.default_rng(SEED)
    d = S.Data.weidner2013()
    grid = S.CloudGrid()
    rows = []
    for xi in ("m2", "flat", "empirical"):
        lik = S.SelectionLikelihood(d, grid, model="M2", xi=xi)
        prior = S.Prior(model="M2", tau=TAU)
        theta_map, lp_map = F.map_estimate(lik, prior, rng)
        chain, _ = F.run_emcee(lik, prior, theta_map, rng)
        lnz, _ = F.laplace_evidence(lik, prior, theta_map, lp_map)
        bf = float(np.exp(lnz - lik.loglike(np.zeros(len(lik.coeffs)))))
        j = lik.coeffs.index("am")
        q = np.percentile(chain[:, j], [16, 50, 84])
        rows.append(dict(xi=xi, am_q16=round(q[0], 3), am_q50=round(q[1], 3),
                         am_q84=round(q[2], 3),
                         prob_am_positive=round(float(np.mean(chain[:, j] > 0)), 5),
                         bf_laplace=round(bf, 3),
                         frac_physical=round(float(np.mean(
                             S.physical_mask(chain, "M2"))), 4)))
        print(f"  xi={xi:10s} am={q[1]:+.2f} [{q[0]:+.2f},{q[2]:+.2f}]  "
              f"P(am>0)={rows[-1]['prob_am_positive']:.1e}  BF={bf:.3g}")

    with open(pit_core.GATE3 / "selection_xi.csv", "w", newline="") as f:
        wr = csv.DictWriter(f, fieldnames=list(rows[0]))
        wr.writeheader()
        wr.writerows(rows)
    print(f"\nwrote {pit_core.GATE3/'selection_xi.csv'}")


if __name__ == "__main__":
    main()
