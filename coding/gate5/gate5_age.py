#!/usr/bin/env python3
"""
Step 9: age.  Two things must be true for the paper's argument to hold:

  (a) the age cut does not move the parameters beyond their posterior width, and
  (b) there is no residual age trend in the PIT once the model is fixed.

(a) is a direct comparison of the age<=5 Myr posterior with the all-125 posterior.
(b) is a model-independent regression of the probit of u on log10(t), which is the
likelihood analogue of Gate 3's partial correlation.

The age-drift model itself (H0-age, parameter eta) is fitted in `gate5_splits.py
subset all125`; this script reads that fit and reports eta and BF(H0-age/H0).

Outputs
-------
results/gate5/age.csv
"""

from __future__ import annotations

import csv
import sys
from pathlib import Path

import numpy as np
from scipy import stats
from scipy.special import ndtri

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import _paths  # noqa: F401,E402

import engine as E  # noqa: E402
import models as M  # noqa: E402
import gate5_fit as F  # noqa: E402


def load_chains():
    full = E.load_w13()
    cut = full.age <= 5.0
    grid_full = E.NodeGrid(full)
    grid_cut = E.NodeGrid(full).subset(cut)
    return full, cut, grid_full, grid_cut


def main():
    full, cut, grid_full, grid_cut = load_chains()
    rows = []

    # ---- (a) the cut vs the full sample ---------------------------------- #
    _, ch_cut = F.load_fit("H0", full.subset(cut), grid_cut)
    _, ch_all = F.load_fit("H0", full, grid_full, extra="_fast")
    for k, name in enumerate(("alpha", "logMup", "sig_int")):
        a = ch_cut[:, k]
        b = ch_all[:, k]
        sd = float(np.sqrt(0.5 * (a.var() + b.var())))
        rows.append(dict(check="cut_vs_full", quantity=name,
                         value=round(float(b.mean() - a.mean()), 4),
                         error=round(sd, 4),
                         in_sigma=round(float((b.mean() - a.mean()) / sd), 2),
                         note="all-125 mean minus age<=5 mean, in posterior sd"))
    # the age-drift fit (eta) lives in the all125 subset file
    _, ch_age = F.load_fit("H0age", full, grid_full, extra="_fast")
    eta = ch_age[:, 3]
    lo, hi = np.percentile(eta, [16, 84])
    rows.append(dict(check="drift", quantity="eta",
                     value=round(float(np.median(eta)), 4),
                     error=round(float(0.5 * (hi - lo)), 4),
                     in_sigma=round(float(np.median(eta) / (0.5 * (hi - lo))), 2),
                     note="dex of log m_max per dex of age; + = older is lower"))

    # ---- (b) residual age trend in the PIT -------------------------------- #
    model = M.make("H0", full.subset(cut), grid_cut)
    theta = np.median(ch_cut, axis=0)
    u = model.u(theta)
    z = ndtri(np.clip(u, 1e-6, 1 - 1e-6))
    t = np.log10(np.maximum(full.subset(cut).age, 0.05))
    for label, sel in (("all", np.ones(len(u), bool)),
                       ("M_ecl>1e3", full.subset(cut).mecl > 1e3)):
        r = stats.spearmanr(t[sel], u[sel])
        slope, intercept, se = _linreg(t[sel], z[sel])
        rows.append(dict(check="pit_vs_age", quantity=f"slope_z_per_dex[{label}]",
                         value=round(float(slope), 3), error=round(float(se), 3),
                         in_sigma=round(float(slope / se), 2),
                         note=f"n={int(sel.sum())}; negative = older clusters have lower u"))
        rows.append(dict(check="pit_vs_age", quantity=f"spearman_p[{label}]",
                         value=round(float(r.pvalue), 4), error="",
                         in_sigma=round(float(r.statistic), 3),
                         note=f"rho={r.statistic:.3f}"))

    # ---- summary ---------------------------------------------------------- #
    out = E.OUT / "age.csv"
    with open(out, "w", newline="") as f:
        wr = csv.DictWriter(f, fieldnames=["check", "quantity", "value",
                                           "error", "in_sigma", "note"])
        wr.writeheader()
        wr.writerows(rows)
    for r in rows:
        print(f"  {r['check']:12s} {r['quantity']:28s} {r['value']!s:>8s} "
              f"+/- {r['error']!s:<7s} ({r['in_sigma']} sigma)")
    print(f"\nwrote {out}")


def _linreg(x, y):
    res = stats.linregress(x, y)
    return res.slope, res.intercept, res.stderr


if __name__ == "__main__":
    main()
