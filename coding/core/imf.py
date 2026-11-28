#!/usr/bin/env python3
"""
Canonical (Kroupa) IMFs as multi-segment power laws, joined continuously.

    xi(m) = A_i * m^-alpha_i      on  [b_i, b_i+1)

The amplitudes A_i are fixed by **continuity at each break**, which is how the
canonical IMF is defined (Kroupa 2001, eq. 2; Weidner+2013, Appendix A). This
matters: normalising each segment by its own integral instead produces a
discontinuous IMF with a mean stellar mass roughly twice too large, and that
error propagates directly into N = M_ecl/<m> and hence into every prediction of
m_max. See contexts/3-gate2-data-and-baseline.md.

Validation anchors (Weidner, Kroupa & Pflamm-Altenburg 2013):
    Appendix A    alpha2 = 2.35 over 0.50 - 150, three segments
    Table 1       N_tot = 1636 at M_ecl = 1e3  =>  <m>(0.1-150) = 0.611
    Fig. 1        m_max quantiles at 1e3 = 25 / 47 / 89
`python imf.py` checks all three.
"""

from __future__ import annotations

import numpy as np

M_MAX = 150.0

# name -> (breaks, alphas). breaks[0] is the lower mass limit.
VARIANTS = {
    # Kroupa (2001) Table 1: single slope 2.3 above 0.5.
    "kroupa2001": ((0.01, 0.08, 0.5, 150.0), (0.3, 1.30, 2.30)),
    # Kroupa (2002) / Weidner+2013 Appendix A: 2.35 above 0.5.
    "kroupa2002": ((0.01, 0.08, 0.5, 150.0), (0.3, 1.30, 2.35)),
    # Same, but with M_ecl defined over 0.1-150 (brown dwarfs excluded),
    # which is the convention used in Weidner+2013 Table 1.
    "kroupa2002_m0.1": ((0.10, 0.5, 150.0), (1.30, 2.35)),
    # Single Salpeter slope over the stellar range.
    "salpeter": ((0.10, 150.0), (2.35,)),
    # DIAGNOSTIC ONLY. A break at 1 M_sun with alpha = 2.7 above it is not a
    # published convention; it is retained so the sensitivity of the test to an
    # unphysical IMF shape can be reported explicitly.
    "kroupa2001_4seg": ((0.01, 0.08, 0.5, 1.0, 150.0), (0.3, 1.30, 2.30, 2.70)),
}

DEFAULT = "kroupa2002"

BREAKS, ALPHAS = VARIANTS[DEFAULT]
_AMP = _NUM = _MAS = _CUM = None
_M_MIN = _M_MAX = None


def _integral(a, b, alpha, power):
    """int_a^b m^(power - alpha) dm."""
    p = power - alpha
    if abs(p + 1.0) < 1e-12:
        return np.log(b / a)
    return (b ** (p + 1) - a ** (p + 1)) / (p + 1)


def _rebuild():
    global _AMP, _NUM, _MAS, _CUM, _M_MIN, _M_MAX
    n = len(ALPHAS)
    amp = [1.0]
    for i in range(1, n):
        # continuity: A_i * b_i^-a_i = A_{i-1} * b_i^-a_{i-1}
        amp.append(amp[-1] * BREAKS[i] ** (ALPHAS[i] - ALPHAS[i - 1]))
    _AMP = np.array(amp)
    _NUM = np.array([_AMP[i] * _integral(BREAKS[i], BREAKS[i + 1], ALPHAS[i], 0)
                     for i in range(n)])
    _MAS = np.array([_AMP[i] * _integral(BREAKS[i], BREAKS[i + 1], ALPHAS[i], 1)
                     for i in range(n)])
    _CUM = np.concatenate(([0.0], np.cumsum(_NUM) / _NUM.sum()))
    _M_MIN, _M_MAX = BREAKS[0], BREAKS[-1]


def configure(variant: str = DEFAULT) -> float:
    """Select an IMF variant in place; returns its mean stellar mass."""
    global BREAKS, ALPHAS
    BREAKS, ALPHAS = VARIANTS[variant]
    _rebuild()
    return mean_mass()


_rebuild()


def mean_mass() -> float:
    """<m> over the full mass range of the selected IMF."""
    return float(_MAS.sum() / _NUM.sum())


def mass_fraction(m_lo: float, m_hi: float = M_MAX) -> float:
    """Fraction of the total stellar mass in ``[m_lo, m_hi]``.

    Needed by the Gate 4 circularity model: when the published census quotes a
    *mass* rather than a number of stars, M_ecl is extrapolated with this
    fraction, not with the number fraction used by ``cdf``.
    """
    num = tot = 0.0
    for i in range(len(ALPHAS)):
        a, b = BREAKS[i], BREAKS[i + 1]
        tot += _MAS[i]
        lo, hi = max(a, m_lo), min(b, m_hi)
        if hi > lo:
            num += _AMP[i] * _integral(lo, hi, ALPHAS[i], 1)
    return num / tot


def mean_mass_above(m_low: float) -> float:
    """<m> restricted to m >= m_low (used to match a tabulated mass scale)."""
    tot_n = tot_m = 0.0
    for i in range(len(ALPHAS)):
        a, b = max(BREAKS[i], m_low), BREAKS[i + 1]
        if b <= a:
            continue
        tot_n += _AMP[i] * _integral(a, b, ALPHAS[i], 0)
        tot_m += _AMP[i] * _integral(a, b, ALPHAS[i], 1)
    return tot_m / tot_n


def cdf(m):
    """Phi(m): fraction of stars below m."""
    m = np.atleast_1d(np.asarray(m, dtype=float))
    out = np.zeros_like(m)
    for i in range(len(ALPHAS)):
        a, b = BREAKS[i], BREAKS[i + 1]
        mc = np.clip(m, a, b)
        # NOTE: the amplitude A_i must enter here. `_integral` returns
        # int m^-alpha dm with no amplitude; `_NUM[i]` is A_i times that
        # integral. Omitting A_i makes cdf return nonsense above the first
        # break (A_0 = 1 hides the error). Found by pit_core.self_test().
        frac = _AMP[i] * _integral(a, mc, ALPHAS[i], 0) / _NUM[i]
        out = np.where(m >= b, _CUM[i + 1],
                       np.where(m > a, _CUM[i] + frac * (_CUM[i + 1] - _CUM[i]), out))
    return np.clip(out, 0.0, 1.0)


def ppf(p):
    """Phi^-1(p) for p in [0, 1]."""
    p = np.atleast_1d(np.asarray(p, dtype=float))
    out = np.full_like(p, np.nan)
    for i in range(len(ALPHAS)):
        lo, hi = _CUM[i], _CUM[i + 1]
        sel = (p > lo) & (p <= hi)
        if not np.any(sel):
            continue
        a, b, al = BREAKS[i], BREAKS[i + 1], ALPHAS[i]
        # u = mass of stars below the target, in units of A_i
        u = (p[sel] - lo) / (hi - lo) * _NUM[i] / _AMP[i]
        if abs(1.0 - al) < 1e-12:
            val = a * np.exp(u)
        else:
            val = (a ** (1 - al) + u * (1 - al)) ** (1 / (1 - al))
        out[sel] = np.clip(val, a, b)
    return out


def n_from_mass(m_ecl, mean=None):
    """Expected number of stars for a cluster of stellar mass m_ecl."""
    return np.asarray(m_ecl, dtype=float) / (mean if mean is not None else mean_mass())


def mmax_quantiles(m_ecl, qs=(1 / 6, 0.5, 5 / 6), mean=None):
    """Exact quantiles of m_max for clusters of mass m_ecl under random sampling."""
    n = n_from_mass(m_ecl, mean)
    return {q: ppf(np.clip(q, 0, 1) ** (1.0 / n)) for q in qs}


def sample_imf(rng, size):
    """Draw `size` stellar masses iid from the selected IMF."""
    return ppf(rng.random(size))


def sample_cluster_mmax(rng, m_ecl, mean=None):
    """Mass-constrained sampling: add stars until the running total reaches m_ecl.

    Kept as a cross-check. This is *not* the definition used by Weidner+2013,
    who draw N from a cluster number function; see coding/gate2/baseline.py.
    """
    m_ecl = float(m_ecl)
    n_est = int(m_ecl / (mean if mean is not None else mean_mass()) * 1.5) + 50
    while True:
        masses = sample_imf(rng, n_est)
        cum = np.cumsum(masses)
        idx = np.searchsorted(cum, m_ecl)
        if idx < n_est - 1:
            return masses[: idx + 1].max()
        n_est *= 2


if __name__ == "__main__":
    print(f"{'variant':18s} {'<m>':>7} {'N(1e3)':>8} {'m_max at 1e3':>22}")
    print("-" * 60)
    for name in VARIANTS:
        configure(name)
        q = mmax_quantiles(1000.0)
        print(f"{name:18s} {mean_mass():7.4f} {1000/mean_mass():8.0f} "
              f"{q[1/6][0]:7.1f} {q[0.5][0]:7.1f} {q[5/6][0]:7.1f}")

    configure(DEFAULT)
    print("\nValidation against Weidner+2013 (kroupa2002):")
    print(f"  <m>(0.1-150) = {mean_mass_above(0.1):.4f}   (Table 1 footnote: 0.61)")
    print(f"  N_tot(1e3)   = {1000/mean_mass_above(0.1):.0f}     (Table 1: 1636)")
    print(f"  mass fraction 0.01-150 = {mass_fraction(0.01):.6f}  (must be 1)")
    q = mmax_quantiles(1000.0)
    print(f"  m_max at 1e3 = {q[1/6][0]:.1f} / {q[0.5][0]:.1f} / {q[5/6][0]:.1f}"
          f"   (Fig. 1: 25 / 47 / 89)")

    # cdf must be the inverse of ppf. A missing segment amplitude here once made
    # cdf return 1.0 for every m > 0.5 (see pit_core.self_test).
    print("\ncdf/ppf consistency:")
    for name in VARIANTS:
        configure(name)
        p = np.array([1e-6, 1e-3, 0.05, 0.5, 0.95, 1 - 1e-6])
        err = np.max(np.abs(cdf(ppf(p)) / p - 1))
        print(f"  {name:18s} max|Phi(Phi^-1(p))/p - 1| = {err:.1e}")
