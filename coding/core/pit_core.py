#!/usr/bin/env python3
"""
Shared engine for the m_max -- M_ecl analysis.

Everything that both the accepted test (coding/gate2/pit_test.py) and the Gate 3
selection model (coding/gate3/selection.py) need is defined once here, so that the
figures and the posteriors can never disagree about what "u" means.

The statistical object is unchanged from contexts/0-condensed-context.md:

    u_i = F(m_max,i | M_ecl,i)

F is estimated from the random-sampling Monte Carlo cloud by a Gaussian kernel
in log10 M_ecl, with bandwidth equal to the median fractional mass error of the
sample. Under H0 (random sampling, correct masses) the u_i are iid U(0,1).

This module is additive: it does not change any existing result, and
`self_test()` guards the numerical invariants that past bugs violated.
"""

from __future__ import annotations

import csv
from pathlib import Path

import numpy as np
from scipy import stats

import imf

ROOT = Path(__file__).resolve().parents[2]
DATA = ROOT / "data"
RESULTS = ROOT / "results"
CACHE = RESULTS / "cache"     # Monte Carlo clouds, regenerable
GATE2 = RESULTS / "gate2"     # accepted-test outputs
GATE3 = RESULTS / "gate3"     # selection-model outputs
FIG = ROOT / "figures"

for _d in (CACHE, GATE2, GATE3):
    _d.mkdir(parents=True, exist_ok=True)

N_SIM = 500_000
BANDWIDTHS = (0.15, 0.20, 0.25, 0.30, 0.35)
DEFAULT_BW = 0.249          # median fractional mass error, 77%, see bandwidth()
LOW_ERROR_FLAG = "low_error"


# --------------------------------------------------------------------------- #
# data
# --------------------------------------------------------------------------- #
def load_catalogue(name: str = "Weidner2013", keep_only: bool = True):
    """Return the rows of unified_clusters.csv for one catalogue."""
    rows = list(csv.DictReader(open(DATA / "unified_clusters.csv")))
    if keep_only:
        rows = [r for r in rows if r["keep"] == "True"]
    return [r for r in rows if r["catalogue"] == name]


def load_primary():
    """The 127 Weidner+2013 clusters that carry the published test."""
    rows = load_catalogue("Weidner2013")
    m = np.array([float(r["M_ecl"]) for r in rows])
    mm = np.array([float(r["m_max"]) for r in rows])
    low = np.array([LOW_ERROR_FLAG in r["flags"] for r in rows])
    return rows, m, mm, low


def float_or_nan(x):
    try:
        return float(x)
    except (TypeError, ValueError):
        return float("nan")


def load_columns(name: str = "Weidner2013"):
    """Numeric columns needed by the Gate 3 selection model.

    age is the upper limit of the quoted bracket (the conservative choice: the
    cluster is at least this old, so an O star has had at least this long to
    disappear). distance is NaN for the four rows W13 leaves blank or ambiguous.
    """
    rows = load_catalogue(name)
    cols = {
        "m_ecl": np.array([float(r["M_ecl"]) for r in rows]),
        "m_max": np.array([float(r["m_max"]) for r in rows]),
        "age": np.array([float_or_nan(r["age_hi"]) for r in rows]),
        "distance": np.array([float_or_nan(r["distance_kpc"]) for r in rows]),
    }
    cols["low_error"] = np.array([LOW_ERROR_FLAG in r["flags"] for r in rows])
    return rows, cols


def bandwidth(rows=None) -> float:
    """Median fractional M_ecl error -> kernel bandwidth in dex."""
    if rows is None:
        rows = load_catalogue("Weidner2013")
    rel = []
    for r in rows:
        lo, hi = r["M_ecl_err_lo"], r["M_ecl_err_hi"]
        if not (lo or hi):
            continue
        rel.append(0.5 * (float(lo or 0) + float(hi or 0)) / float(r["M_ecl"]))
    return float(np.median(np.log10(1.0 + np.array(rel))))


# --------------------------------------------------------------------------- #
# Monte Carlo cloud
# --------------------------------------------------------------------------- #
def get_simulation(variant: str, n: int = N_SIM):
    """Cached (M_ecl, m_max) cloud for one IMF variant."""
    cache = CACHE / f"rs_cloud_{variant}.npz"
    if cache.exists():
        d = np.load(cache)
        return d["mass"], d["mmax"]
    from baseline import sample_clusters

    imf.configure(variant)
    mass, mmax = sample_clusters(n)
    np.savez_compressed(cache, mass=mass, mmax=mmax)
    return mass, mmax


# --------------------------------------------------------------------------- #
# the test
# --------------------------------------------------------------------------- #
class KernelCDF:
    """F(m_max | M_ecl) from a cloud, Gaussian kernel in log10 M_ecl.

    Sorting once and reusing the arrays makes the Gate 3 grid integrals cheap:
    every evaluation is a weighted count, never a re-sort.
    """

    def __init__(self, mass_sim, mmax_sim, bw: float = DEFAULT_BW):
        self.bw = float(bw)
        order = np.argsort(np.log10(mass_sim))
        self.log_mass = np.log10(np.asarray(mass_sim, float))[order]
        self.mmax = np.asarray(mmax_sim, float)[order]

    def __call__(self, m_ecl, m_max):
        """Vectorised F(m_max|M_ecl); broadcasts over inputs."""
        lm = np.atleast_1d(np.log10(np.asarray(m_ecl, float)))
        mx = np.atleast_1d(np.asarray(m_max, float))
        lm, mx = np.broadcast_arrays(lm, mx)
        out = np.empty(lm.size)
        for k in range(lm.size):
            w = np.exp(-0.5 * ((self.log_mass - lm.flat[k]) / self.bw) ** 2)
            out[k] = np.sum(w * (self.mmax <= mx.flat[k])) / w.sum()
        return out.reshape(lm.shape)

    def density(self, m_ecl, m_max, eps=1e-3):
        """Kernel density p(log m_max | M_ecl) on a grid, via finite differences."""
        lmx = np.log10(np.atleast_1d(np.asarray(m_max, float)))
        hi = self(m_ecl, 10 ** (lmx + eps))
        lo = self(m_ecl, 10 ** (lmx - eps))
        return (hi - lo) / (2 * eps * np.log(10.0))


def pit_values(m_obs, mmax_obs, mass_sim, mmax_sim, bw):
    """u_i = F(m_max,i | M_ecl,i). Thin wrapper kept for the original scripts."""
    return KernelCDF(mass_sim, mmax_sim, bw)(m_obs, mmax_obs)


def summarise(u):
    """KS test against uniformity plus the shape diagnostics used in the paper."""
    k = stats.kstest(u, "uniform")
    return dict(n=len(u), D=round(float(k.statistic), 4), p=float(k.pvalue),
                median_u=round(float(np.median(u)), 4),
                frac_below_1_6=round(float(np.mean(u < 1 / 6)), 4),
                frac_above_5_6=round(float(np.mean(u > 5 / 6)), 4))


def high_mass_mask(m_ecl, threshold=1e3):
    return np.asarray(m_ecl) > threshold


# --------------------------------------------------------------------------- #
# guards
# --------------------------------------------------------------------------- #
def self_test(verbose: bool = True):
    """Numerical invariants. Each one corresponds to a bug that actually occurred."""
    checks = []

    # 1. cdf and ppf must be inverses (the missing-amplitude bug in imf.cdf).
    for variant in imf.VARIANTS:
        imf.configure(variant)
        p = np.array([1e-6, 1e-3, 0.05, 0.5, 0.95, 1 - 1e-6])
        err = float(np.max(np.abs(imf.cdf(imf.ppf(p)) / p - 1)))
        checks.append((f"imf.cdf/ppf inverse [{variant}]", err < 1e-6, err))

    imf.configure(imf.DEFAULT)

    # 2. F must be a CDF: monotone in m_max, bounded, -> 0 / -> 1.
    mass, mmax = get_simulation(imf.DEFAULT)
    F = KernelCDF(mass, mmax)
    m_grid = np.logspace(-0.5, 2.5, 60)
    f = F(np.full_like(m_grid, 1e3), m_grid)
    checks.append(("F monotone in m_max", bool(np.all(np.diff(f) >= -1e-12)),
                   float(np.min(np.diff(f)))))
    checks.append(("F(0+) -> 0", f[0] < 1e-3, float(f[0])))
    checks.append(("F(large) -> 1", f[-1] > 0.999, float(f[-1])))

    # 3. The published bandwidth must be reproduced.
    bw = bandwidth()
    checks.append(("bandwidth = 0.249 dex", abs(bw - DEFAULT_BW) < 5e-4, bw))

    # 4. The published headline must be reproduced from the cached cloud.
    _, m, mm, _ = load_primary()
    u = F(m, mm)
    s = summarise(u)
    checks.append(("n = 127 clusters", s["n"] == 127, s["n"]))
    checks.append(("median u ~ 0.235", abs(s["median_u"] - 0.235) < 5e-3,
                   s["median_u"]))
    checks.append(("KS p < 1e-3", s["p"] < 1e-3, s["p"]))
    u_hi = u[high_mass_mask(m)]
    checks.append(("high-mass median u ~ 0.08",
                   abs(float(np.median(u_hi)) - 0.08) < 0.02,
                   float(np.median(u_hi))))

    ok = all(c[1] for c in checks)
    if verbose:
        for name, passed, val in checks:
            print(f"  [{'ok' if passed else 'FAIL'}] {name:38s} {val}")
    return ok


if __name__ == "__main__":
    print("pit_core self-test")
    raise SystemExit(0 if self_test() else 1)
