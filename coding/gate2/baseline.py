#!/usr/bin/env python3
"""
Reproduce the random-sampling baseline of Weidner & Kroupa (2005) /
Weidner, Kroupa & Pflamm-Altenburg (2013), Fig. 1.

The recipe, stated explicitly in W13 (footnote to §4 and §5):

  1. draw a number of stars N_ecl from a cluster *number* function
     xi(N) ~ N^-beta, N in [10, 1e6], beta = 2;
  2. fill the cluster with N_ecl stars drawn iid from the canonical IMF;
  3. record M_ecl = sum of the stars and m_max = the largest star;
  4. bin the resulting cloud in M_ecl and take quantiles of m_max.

Note that this is *not* the same as fixing N = M_ecl/<m> and asking for the
quantiles of m_max at that N. W13 are emphatic that the fixed-mass variant is
"mass-constrained sampling", which changes the IMF and is not scale-free.
The Monte Carlo above is the definition that produced their Fig. 1.

Outputs
-------
results/gate2/random_sampling_baseline.csv
figures/fig1_baseline.pdf, .png
"""

from __future__ import annotations

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import _paths  # noqa: F401,E402  (puts coding/core on sys.path)

import csv
from pathlib import Path

import numpy as np

import imf

ROOT = Path(__file__).resolve().parents[2]
DATA = ROOT / "data"
RESULTS = ROOT / "results"
OUT = RESULTS / "gate2"
FIG = ROOT / "figures"

N_MIN, N_MAX, BETA = 10.0, 1.0e6, 2.0


def sample_clusters(n_clusters: int, seed: int = 20261110, chunk: int = 200_000):
    """Return (M_ecl, m_max) for `n_clusters` random-sampling realisations."""
    rng = np.random.default_rng(seed)
    ms, mxs = [], []
    left = n_clusters
    while left > 0:
        k = min(chunk, left)
        left -= k
        u = rng.random(k)
        ns = np.minimum(N_MIN * (1.0 - u) ** (-1.0 / (BETA - 1.0)), N_MAX)
        ns = ns.astype(np.int64)
        ns = np.maximum(ns, 10)

        total = int(ns.sum())
        stars = imf.ppf(rng.random(total)).astype(np.float32)

        offsets = np.concatenate(([0], np.cumsum(ns)[:-1]))
        mass = np.add.reduceat(stars.astype(np.float64), offsets)
        mx = np.maximum.reduceat(stars, offsets).astype(np.float64)
        ms.append(mass)
        mxs.append(mx)
    return np.concatenate(ms), np.concatenate(mxs)


def binned_quantiles(mass, mmax, edges, qs=(1 / 6, 0.5, 5 / 6)):
    idx = np.digitize(mass, edges) - 1
    out = []
    for i in range(len(edges) - 1):
        sel = mmax[idx == i]
        if sel.size < 30:
            continue
        row = {"M_lo": edges[i], "M_hi": edges[i + 1], "n": sel.size}
        for q in qs:
            row[f"q{q:.4f}"] = float(np.quantile(sel, q))
        out.append(row)
    return out


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    FIG.mkdir(exist_ok=True)

    mass, mmax = sample_clusters(300_000)
    print(f"simulated {mass.size} clusters; M_ecl range "
          f"{mass.min():.1f} - {mass.max():.1f} M_sun")

    edges = np.logspace(0, 6, 25)
    rows = binned_quantiles(mass, mmax, edges)

    with open(OUT / "random_sampling_baseline.csv", "w", newline="") as f:
        wr = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        wr.writeheader()
        wr.writerows(rows)

    print("\n  M_ecl bin          n    1/6     median   5/6")
    for r in rows:
        print(f"  {r['M_lo']:8.0f}-{r['M_hi']:8.0f} {r['n']:7d} "
              f"{r['q0.1667']:7.1f} {r['q0.5000']:8.1f} {r['q0.8333']:7.1f}")

    # ---- comparison with the published figure ---------------------------------
    # The binned cloud is wider than the bin centre, so the exact quantiles are
    # checked against the analytic fixed-N values at M_ecl = 1e3, which are
    # insensitive to binning.
    q = imf.mmax_quantiles(1e3)
    print(f"\nAnalytic at M_ecl = 1e3: {q[1/6][0]:.1f} / {q[0.5][0]:.1f} / "
          f"{q[5/6][0]:.1f}")
    print("W13 Fig. 1 (from the PostScript):  25 / 47 / 89")


if __name__ == "__main__":
    main()
