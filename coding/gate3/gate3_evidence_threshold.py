#!/usr/bin/env python3
"""
Gate 3: evidence for a *monotone* detection threshold.

The evidence run in gate3_fit.py uses two prior regions:

  symmetric   a_k ~ N(0, tau^2), no sign restriction
  sign        a_m > 0, a_mM < 0, a_mt/a_md < 0

Neither is the right region for the scientific question. The symmetric region
answers "is there any m_max dependence at all", and the sign region still admits
functions whose slope in m_max goes negative in the richest or most distant
clusters -- which is exactly how the deficit can be faked. A detection threshold
must be non-decreasing in m_max at the clusters we actually have.

This script computes the evidence over that region by grid quadrature, for the
models where quadrature is affordable (M1, M2), and estimates the prior mass of
the region for M3, where 7-D quadrature is not.

Outputs
-------
results/gate3/selection_evidence_threshold.csv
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

TAUS = (0.5, 1.0, 2.0)


def quadrature_threshold(lik, prior, model, tau, n):
    names = ("a0",) + S.MODELS[model]
    ranges = []
    for name in names:
        if name == "a0":
            ranges.append(np.linspace(-6, 6, n))
        elif name == "am":
            ranges.append(np.linspace(0, 5 * tau, n))
        elif name in ("amM", "amt", "amd"):
            ranges.append(np.linspace(-5 * tau, 0, n))
        else:
            ranges.append(np.linspace(-5 * tau, 5 * tau, n))
    grids = np.meshgrid(*ranges, indexing="ij")
    A = np.c_[tuple(g.ravel() for g in grids)]
    vol = float(np.prod([r[1] - r[0] for r in ranges]))
    keep = S.physical_mask(A, model, lik=lik, monotone=True)
    frac = float(keep.mean())
    if not keep.any():
        return None, 0.0
    A = A[keep]
    lp = np.array([lik.loglike(x) for x in A]) + prior.logpdf(A)
    mx = lp.max()
    # see gate3_fit.quadrature_evidence: do not divide by the volume fraction
    return mx + np.log(np.exp(lp - mx).sum() * vol), frac


def main():
    d = S.Data.weidner2013()
    grid = S.CloudGrid()
    rows = []

    for model in ("M1", "M2"):
        for tau in TAUS:
            lik = S.SelectionLikelihood(d, grid, model=model)
            prior = S.Prior(model=model, tau=tau)
            lnz0 = lik.loglike(np.zeros(len(lik.coeffs)))
            n = 41 if len(lik.coeffs) <= 2 else 21
            lnz, frac = quadrature_threshold(lik, prior, model, tau, n)
            bf = float(np.exp(lnz - lnz0)) if lnz is not None else 0.0
            rows.append(dict(model=model, tau=tau, lnz_m0=round(lnz0, 3),
                             lnz_threshold=round(lnz, 3) if lnz else "",
                             bf_threshold=round(bf, 4),
                             prior_mass=frac, n_grid=n))
            print(f"  {model} tau={tau}: BF(threshold)= {bf:.3g}   "
                  f"prior mass in region = {frac:.2e}")

    # M3: quadrature is impossible in 7-D; report the prior mass instead.
    for tau in TAUS:
        lik = S.SelectionLikelihood(d, grid, model="M3")
        prior = S.Prior(model="M3", tau=tau)
        rng = np.random.default_rng(20261118)
        A = prior.sample(rng, 400_000)
        frac = float(S.physical_mask(A, "M3", lik=lik, monotone=True).mean())
        rows.append(dict(model="M3", tau=tau, lnz_m0="", lnz_threshold="",
                         bf_threshold="", prior_mass=frac, n_grid=400_000))
        print(f"  M3 tau={tau}: prior mass of monotone-threshold region = "
              f"{frac:.2e} (400k draws)")

    with open(pit_core.GATE3 / "selection_evidence_threshold.csv", "w",
              newline="") as f:
        wr = csv.DictWriter(f, fieldnames=list(rows[0]))
        wr.writeheader()
        wr.writerows(rows)
    print(f"\nwrote {pit_core.GATE3/'selection_evidence_threshold.csv'}")


if __name__ == "__main__":
    main()
