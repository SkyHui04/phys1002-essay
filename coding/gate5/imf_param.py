#!/usr/bin/env python3
"""
Parametric IMF for the Gate 5 hierarchical fit.

`core/imf.py` fixes one variant at a time by mutating module globals, which is
fine for a grid of published conventions but not for a sampler that needs
(alpha_high, M_up) to vary continuously. This module re-implements the same
object -- a three-segment power law joined by **continuity at the breaks** --
as an ordinary class, and proves it is the same object:

    ParamIMF(2.35, 150) == imf.VARIANTS["kroupa2002"]   (to machine precision)

Only the high-mass slope and the upper truncation are free; the low-mass
segments (0.3 below 0.08, 1.30 to 0.5) are held at the canonical values, which
is the standard "vary the IMF slope" test.

`sample_cloud` uses the same N ~ xi(N) prop N^-2 recipe as
`coding/gate2/baseline.py`, the same seed and the same chunking, so at
(2.35, 150) it reproduces `results/cache/rs_cloud_kroupa2002.npz`
**bit-identically**. That is the regression anchor for the whole gate.
"""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import _paths  # noqa: F401,E402  (puts coding/core on sys.path)

import imf  # noqa: E402

N_MIN, N_MAX, BETA = 10.0, 1.0e6, 2.0
SEED = 20261110                      # identical to gate2/baseline.py


class ParamIMF:
    """xi(m) = A_i m^-a_i on [b_i, b_i+1), A_i fixed by continuity at each break."""

    def __init__(self, alpha_high: float = 2.35, m_up: float = 150.0,
                 alpha_low: float = 0.30, alpha_mid: float = 1.30,
                 breaks=(0.01, 0.08, 0.5)):
        self.alpha_high = float(alpha_high)
        self.m_up = float(m_up)
        self.breaks = np.array(list(breaks) + [self.m_up], float)
        self.alphas = np.array([alpha_low, alpha_mid, self.alpha_high], float)

        n = len(self.alphas)
        amp = [1.0]
        for i in range(1, n):
            # continuity: A_i b_i^-a_i = A_{i-1} b_i^-a_{i-1}
            amp.append(amp[-1] * self.breaks[i] ** (self.alphas[i] - self.alphas[i - 1]))
        self.amp = np.array(amp)

        self.num = np.array([self.amp[i] * self._integral(
            self.breaks[i], self.breaks[i + 1], self.alphas[i], 0) for i in range(n)])
        self.mas = np.array([self.amp[i] * self._integral(
            self.breaks[i], self.breaks[i + 1], self.alphas[i], 1) for i in range(n)])
        self.cum = np.concatenate(([0.0], np.cumsum(self.num) / self.num.sum()))
        self.mean = float(self.mas.sum() / self.num.sum())

    @staticmethod
    def _integral(a, b, alpha, power):
        """int_a^b m^(power - alpha) dm."""
        p = power - alpha
        if abs(p + 1.0) < 1e-12:
            return np.log(b / a)
        return (b ** (p + 1) - a ** (p + 1)) / (p + 1)

    # -- distribution ------------------------------------------------------- #
    def cdf(self, m):
        """Phi(m): fraction of stars below m (number fraction)."""
        m = np.atleast_1d(np.asarray(m, float))
        out = np.zeros_like(m)
        for i in range(len(self.alphas)):
            a, b = self.breaks[i], self.breaks[i + 1]
            mc = np.clip(m, a, b)
            frac = self.amp[i] * self._integral(a, mc, self.alphas[i], 0) / self.num[i]
            out = np.where(m >= b, self.cum[i + 1],
                           np.where(m > a,
                                    self.cum[i] + frac * (self.cum[i + 1] - self.cum[i]),
                                    out))
        return np.clip(out, 0.0, 1.0)

    def ppf(self, p):
        """Phi^-1(p) for p in [0, 1]."""
        p = np.atleast_1d(np.asarray(p, float))
        out = np.full_like(p, np.nan)
        for i in range(len(self.alphas)):
            lo, hi = self.cum[i], self.cum[i + 1]
            sel = (p > lo) & (p <= hi)
            if not np.any(sel):
                continue
            a, b, al = self.breaks[i], self.breaks[i + 1], self.alphas[i]
            u = (p[sel] - lo) / (hi - lo) * self.num[i] / self.amp[i]
            if abs(1.0 - al) < 1e-12:
                val = a * np.exp(u)
            else:
                val = (a ** (1 - al) + u * (1 - al)) ** (1 / (1 - al))
            out[sel] = np.clip(val, a, b)
        return out

    def survival(self, m):
        return 1.0 - self.cdf(m)

    # -- sorted / optimal sampling ----------------------------------------- #
    def sorted_mmax(self, m_ecl, n_grid: int = 1200):
        """m_max such that N_stars * P(>m_max) = 1 (Weidner & Kroupa 2004).

        The most massive star a cluster can have if its stars are sorted, i.e.
        the mass above which exactly one star is expected. Capped at the IMF
        upper limit and floored at its lower limit.

        Solved by monotone interpolation of P(>m) in log m; the survival
        function is strictly decreasing, so this is exact to the grid.
        """
        n = np.atleast_1d(np.asarray(m_ecl, float)) / self.mean
        target = 1.0 / np.maximum(n, 1.0)

        m = np.exp(np.linspace(np.log(self.breaks[0] * 1.001),
                               np.log(self.breaks[-1]), n_grid))
        s = self.survival(m)
        log_s = np.log(np.maximum(s, 1e-300))[::-1]        # increasing
        log_m = np.log(m)[::-1]                            # decreasing
        out = np.exp(np.interp(np.log(target), log_s, log_m))
        return np.clip(out, self.breaks[0], self.breaks[-1])

    # -- number of stars ---------------------------------------------------- #
    def n_stars(self, m_ecl):
        return np.asarray(m_ecl, float) / self.mean


def sample_cloud(pimf: ParamIMF, n_clusters: int, seed: int = SEED,
                 chunk: int = 200_000):
    """(M_ecl, m_max) for `n_clusters` random-sampling realisations.

    Identical recipe, seed and chunking to `coding/gate2/baseline.py`, so the
    same N draws and the same uniforms are used for every IMF in the node grid.
    That common-random-number structure is what makes the interpolated
    log-likelihood smooth in (alpha, M_up).
    """
    rng = np.random.default_rng(seed)
    ms, mxs = [], []
    left = n_clusters
    while left > 0:
        k = min(chunk, left)
        left -= k
        u = rng.random(k)
        ns = np.minimum(N_MIN * (1.0 - u) ** (-1.0 / (BETA - 1.0)), N_MAX).astype(np.int64)
        ns = np.maximum(ns, 10)

        total = int(ns.sum())
        stars = pimf.ppf(rng.random(total)).astype(np.float32)
        offsets = np.concatenate(([0], np.cumsum(ns)[:-1]))
        ms.append(np.add.reduceat(stars.astype(np.float64), offsets))
        mxs.append(np.maximum.reduceat(stars, offsets).astype(np.float64))
    return np.concatenate(ms), np.concatenate(mxs)


# --------------------------------------------------------------------------- #
def self_test(verbose: bool = True) -> bool:
    """The class must be the published IMF at the published parameters."""
    checks = []

    p = ParamIMF(2.35, 150.0)
    imf.configure("kroupa2002")
    checks.append(("mean mass", abs(p.mean - imf.mean_mass()) < 1e-12,
                   (p.mean, imf.mean_mass())))

    m = np.array([0.005, 0.01, 0.02, 0.08, 0.1, 0.4, 0.5, 0.9, 1.0,
                  10.0, 100.0, 149.0, 150.0])
    err = float(np.max(np.abs(p.cdf(m) - imf.cdf(m))))
    checks.append(("cdf vs imf.cdf", err < 1e-12, err))

    q = np.array([1e-4, 1e-2, 0.1, 0.5, 0.9, 0.999])
    err = float(np.max(np.abs(p.ppf(q) - imf.ppf(q)) / imf.ppf(q)))
    checks.append(("ppf vs imf.ppf", err < 1e-10, err))

    # ppf/cdf round trip across all three segments
    mm = np.exp(np.linspace(np.log(0.011), np.log(149.0), 500))
    err = float(np.max(np.abs(p.cdf(p.ppf(p.cdf(mm))) - p.cdf(mm))))
    checks.append(("cdf/ppf round trip", err < 1e-9, err))

    # sorted relation vs brute-force inversion of the survival function
    brute = []
    for M in (10.0, 100.0, 1e3, 1e4):
        target = 1.0 / (M / p.mean)
        mg = np.exp(np.linspace(np.log(0.01), np.log(150.0), 200_000))
        s = p.survival(mg)
        brute.append(np.interp(-target, -s, mg))
    brute = np.array(brute)
    got = p.sorted_mmax(np.array([10.0, 100.0, 1e3, 1e4]))
    err = float(np.max(np.abs(got / brute - 1)))
    checks.append(("sorted_mmax vs brute force", err < 2e-3, err))

    # monotone in M, capped by M_up
    ms = p.sorted_mmax(np.logspace(0.5, 6, 40))
    checks.append(("sorted_mmax monotone", bool(np.all(np.diff(ms) >= -1e-9)),
                   float(np.min(np.diff(ms)))))
    checks.append(("sorted_mmax <= M_up", bool(np.all(ms <= 150.0 + 1e-9)), float(ms.max())))

    # cloud regression against the cached published cloud
    cache = Path(__file__).resolve().parents[2] / "results" / "cache" / "rs_cloud_kroupa2002.npz"
    if cache.exists():
        d = np.load(cache)
        mass, mmax = sample_cloud(p, 500_000)
        checks.append(("cloud bit-identical to cache",
                       np.array_equal(d["mass"], mass) and np.array_equal(d["mmax"], mmax),
                       (float(np.max(np.abs(d["mass"] - mass))),
                        float(np.max(np.abs(d["mmax"] - mmax))))))

    ok = all(c[1] for c in checks)
    if verbose:
        for name, passed, val in checks:
            print(f"  [{'ok' if passed else 'FAIL'}] {name:32s} {val}")
    return ok


if __name__ == "__main__":
    print("imf_param self-test")
    raise SystemExit(0 if self_test() else 1)
