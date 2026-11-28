#!/usr/bin/env python3
"""
Gate 4, step 3: a random-sampling cloud that also records the stellar census.

The accepted test (`coding/gate2/baseline.py`) keeps only (M_ecl, m_max). The
circularity model needs the *counts* that W13 would have measured in each
simulated cluster, because that is what their estimator consumes. This module
regenerates the cloud with the identical seed and chunking, so that

    mass, mmax  ==  results/cache/rs_cloud_<variant>.npz

to machine precision (asserted in `main`), and adds

    counts[j, k]  = number of stars in cluster j above thresholds[k]
    mabove[j, k]  = stellar mass in cluster j above mass_thresholds[k]

Nothing else changes: same xi(N) ~ N^-2 on [10, 1e6], same iid IMF draws.

Outputs
-------
results/cache/rs_counts_<variant>.npz
"""

from __future__ import annotations

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import _paths  # noqa: F401,E402

import numpy as np

import imf
import pit_core

N_MIN, N_MAX, BETA = 10.0, 1.0e6, 2.0
SEED = 20261110          # must match gate2/baseline.py
CHUNK = 200_000
MASS_THRESHOLDS = (1.6, 2.39)   # the two mass-branch rows in W13 Table 4


def thresholds_from_data():
    """Union of every census mass limit in the table, whichever branch.

    Including the literature-branch limits too costs nothing and guarantees the
    grid covers a cluster that changes branch under a different IMF variant.
    """
    import csv
    los, his = set(), set()
    for r in csv.DictReader(open(pit_core.RESULTS / "gate4" / "estimator_validation.csv")):
        if not r["m_lo"]:
            continue
        los.add(round(float(r["m_lo"]), 4))
        if float(r["m_hi"]) < 150.0:
            his.add(round(float(r["m_hi"]), 4))
    # 150 is the IMF limit: N(>150) = 0, kept implicitly.
    return np.array(sorted(los | his | {150.0}), dtype=float)


def sample_clusters_with_counts(n_clusters, thresholds, mass_thresholds,
                                seed=SEED, chunk=CHUNK):
    """Same draws as gate2/baseline.sample_clusters, plus census arrays."""
    rng = np.random.default_rng(seed)
    thresholds = np.asarray(thresholds, float)
    mass_thresholds = np.asarray(mass_thresholds, float)
    ms, mxs, cnts, mabs = [], [], [], []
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

        cnt = np.empty((k, thresholds.size), np.int32)
        for j, t in enumerate(thresholds):
            cnt[:, j] = np.add.reduceat((stars > t).astype(np.int32), offsets)

        mab = np.empty((k, mass_thresholds.size), np.float64)
        for j, t in enumerate(mass_thresholds):
            mab[:, j] = np.add.reduceat(
                np.where(stars > t, stars, 0).astype(np.float64), offsets)

        ms.append(mass)
        mxs.append(mx)
        cnts.append(cnt)
        mabs.append(mab)
    return (np.concatenate(ms), np.concatenate(mxs),
            np.concatenate(cnts), np.concatenate(mabs))


def path(variant):
    return pit_core.CACHE / f"rs_counts_{variant}.npz"


def get(variant=imf.DEFAULT, regenerate=False):
    """Cached (mass, mmax, counts, thresholds, mabove, mass_thresholds)."""
    p = path(variant)
    if p.exists() and not regenerate:
        d = np.load(p)
        return (d["mass"], d["mmax"], d["counts"], d["thresholds"],
                d["mabove"], d["mass_thresholds"])
    imf.configure(variant)
    th = thresholds_from_data()
    mass, mmax, cnt, mab = sample_clusters_with_counts(
        pit_core.N_SIM, th, MASS_THRESHOLDS)
    np.savez_compressed(p, mass=mass, mmax=mmax, counts=cnt, thresholds=th,
                        mabove=mab, mass_thresholds=np.array(MASS_THRESHOLDS))
    return mass, mmax, cnt, th, mab, np.array(MASS_THRESHOLDS)


def main():
    import time
    variants = sys.argv[1:] or [imf.DEFAULT]
    for v in variants:
        t0 = time.time()
        print(f"[{v}] generating {pit_core.N_SIM} clusters ...", flush=True)
        out = get(v, regenerate=True)
        mass, mmax, cnt, th, mab, mth = out
        print(f"  {time.time()-t0:.1f} s   counts {cnt.shape}  "
              f"thresholds {th.size}  M_ecl {mass.min():.0f}-{mass.max():.0f}")

        # regression against the accepted cloud
        ref = pit_core.CACHE / f"rs_cloud_{v}.npz"
        if ref.exists():
            d = np.load(ref)
            dm = float(np.max(np.abs(d["mass"] - mass)))
            dx = float(np.max(np.abs(d["mmax"] - mmax)))
            ok = dm < 1e-6 and dx < 1e-6
            print(f"  vs rs_cloud_{v}.npz: max|dM|={dm:.2e} max|dmmax|={dx:.2e} "
                  f"[{'ok' if ok else 'MISMATCH'}]")
            if not ok:
                raise SystemExit(1)
        print(f"  wrote {path(v)}")


if __name__ == "__main__":
    main()
