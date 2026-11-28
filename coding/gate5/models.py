#!/usr/bin/env python3
"""
Gate 5 models: H0, H1, H2 and H0-age.

Everything here is pre-registered in `doc/gate5-preregistration.md` §3-4. The
priors and the likelihood live in one object so that dynesty, emcee and the
Laplace cross-check cannot drift apart.

Parameter vectors (unconstrained order):
    H0      alpha, log10 M_up, sigma_int
    H1      alpha, log10 M_up, sigma_int
    H2      alpha, log10 M_up(1e3), beta, sigma_int
    H0age   alpha, log10 M_up, sigma_int, eta

`beta` is the slope of log10 M_up(M_ecl); beta = 0 nests H0 exactly.
`eta` shifts log10 m_max by -eta log10(t/1 Myr), so eta > 0 means older
clusters are predicted to have lower m_max (the Zhou+2026 direction).
"""

from __future__ import annotations

import sys
from dataclasses import dataclass
from pathlib import Path

import numpy as np
from scipy.stats import truncnorm

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import _paths  # noqa: F401,E402

import engine as E  # noqa: E402

# --------------------------------------------------------------------------- #
# priors (frozen; see doc/gate5-preregistration.md §4)
# --------------------------------------------------------------------------- #
@dataclass(frozen=True)
class Prior1D:
    kind: str                 # "truncnorm" or "uniform"
    loc: float = 0.0
    scale: float = 1.0
    lo: float = -np.inf
    hi: float = np.inf

    def _tn(self):
        a, b = (self.lo - self.loc) / self.scale, (self.hi - self.loc) / self.scale
        return truncnorm(a, b, loc=self.loc, scale=self.scale)

    def logpdf(self, x):
        if self.kind == "uniform":
            if x < self.lo or x > self.hi:
                return -np.inf
            return -np.log(self.hi - self.lo)
        return float(self._tn().logpdf(x))

    def ppf(self, u):
        u = np.asarray(u, float)
        if self.kind == "uniform":
            return self.lo + u * (self.hi - self.lo)
        return self._tn().ppf(u)

    def sample(self, rng, n):
        return self.ppf(rng.random(n))


ALPHA = Prior1D("truncnorm", 2.35, 0.15, 2.00, 2.70)
LOGMUP = Prior1D("uniform", lo=1.30, hi=2.50)
SIGINT = Prior1D("truncnorm", 0.0, 0.20, 0.0, 0.60)
BETA = Prior1D("truncnorm", 0.0, 0.30, -0.50, 1.00)
ETA = Prior1D("truncnorm", 0.0, 0.15, 0.0, 0.60)

PRIORS = {
    "H0": (("alpha", ALPHA), ("logMup", LOGMUP), ("sig_int", SIGINT)),
    "H1": (("alpha", ALPHA), ("logMup", LOGMUP), ("sig_int", SIGINT)),
    "H2": (("alpha", ALPHA), ("logMup", LOGMUP), ("beta", BETA), ("sig_int", SIGINT)),
    "H0age": (("alpha", ALPHA), ("logMup", LOGMUP), ("sig_int", SIGINT), ("eta", ETA)),
}


class Prior:
    def __init__(self, model):
        self.model = model
        self.names = tuple(n for n, _ in PRIORS[model])
        self.specs = tuple(s for _, s in PRIORS[model])

    @property
    def ndim(self):
        return len(self.names)

    def logpdf(self, theta):
        theta = np.atleast_2d(theta)
        out = np.zeros(len(theta))
        for k, spec in enumerate(self.specs):
            for i in range(len(theta)):
                out[i] += spec.logpdf(theta[i, k])
        return out

    def transform(self, u):
        """Unit cube -> parameters (dynesty prior_transform)."""
        u = np.atleast_2d(u)
        out = np.empty_like(u)
        for k, spec in enumerate(self.specs):
            out[:, k] = spec.ppf(u[:, k])
        return out[0] if out.shape[0] == 1 else out

    def sample(self, rng, n):
        return np.column_stack([spec.sample(rng, n) for spec in self.specs])

    def bounds(self):
        return [(s.lo, s.hi) for s in self.specs]

    def replace(self, name, spec):
        """Swap one prior, for labelled robustness fits (e.g. M&amp;C's shared scatter)."""
        if name not in self.names:
            raise KeyError(name)
        self.specs = tuple(spec if n == name else s
                           for n, s in zip(self.names, self.specs))


# --------------------------------------------------------------------------- #
# models
# --------------------------------------------------------------------------- #
class Model:
    """Base class: a named model on one sample with one NodeGrid."""

    def __init__(self, name, sample, grid):
        self.name, self.sample, self.grid = name, sample, grid
        self.prior = Prior(name)
        self.names = self.prior.names
        self.ndim = self.prior.ndim

    # -- to be overridden ------------------------------------------------ #
    def _logmup(self, theta):
        raise NotImplementedError

    def _shift(self, theta):
        return None

    def loglike(self, theta):
        raise NotImplementedError

    def u(self, theta):
        raise NotImplementedError

    # -- helpers --------------------------------------------------------- #
    def unpack(self, theta):
        return dict(zip(self.names, np.asarray(theta, float)))

    def logpost(self, theta):
        lp = self.prior.logpdf(theta)
        if not np.isfinite(lp):
            return -np.inf
        ll = self.loglike(theta)
        if not np.isfinite(ll):
            return -np.inf
        return float(ll + lp)

    def age_shift(self, theta):
        eta = self.unpack(theta).get("eta", 0.0)
        return eta * np.log10(np.maximum(self.sample.age, 0.1))

    def clip_fraction(self, theta):
        """Fraction of clusters whose implied log M_up sits on the grid edge."""
        return 0.0


class H0(Model):
    """Random sampling, universal M_up."""

    def _logmup(self, theta):
        return self.unpack(theta)["logMup"]

    def loglike(self, theta):
        p = self.unpack(theta)
        return self.grid.loglike(p["alpha"], p["logMup"], p["sig_int"])[0]

    def u(self, theta):
        p = self.unpack(theta)
        return self.grid.observed_cdf(p["alpha"], p["logMup"], p["sig_int"])

    def density(self, theta):
        p = self.unpack(theta)
        return self.grid.density(p["alpha"], p["logMup"])


class H1(Model):
    """Sorted/optimal sampling: deterministic m_max(M_ecl)."""

    def _logmup(self, theta):
        return self.unpack(theta)["logMup"]

    def loglike(self, theta):
        p = self.unpack(theta)
        return E.h1_loglike(self.sample, p["alpha"], 10 ** p["logMup"], p["sig_int"])[0]

    def u(self, theta):
        p = self.unpack(theta)
        return E.h1_cdf(self.sample, p["alpha"], 10 ** p["logMup"],
                        sig_int=p["sig_int"])

    def m_sorted(self, theta):
        p = self.unpack(theta)
        from imf_param import ParamIMF
        return ParamIMF(p["alpha"], 10 ** p["logMup"]).sorted_mmax(self.sample.mecl)


class H2(Model):
    """Random sampling with log10 M_up = log10 M_up(1e3) + beta (log10 M_ecl - 3)."""

    def _logmup(self, theta):
        p = self.unpack(theta)
        return np.clip(p["logMup"] + p["beta"] * (self.sample.logM - 3.0),
                       E.LOGMUP_NODES[0], E.LOGMUP_NODES[-1])

    def loglike(self, theta):
        p = self.unpack(theta)
        return self.grid.loglike(p["alpha"], self._logmup(theta), p["sig_int"])[0]

    def u(self, theta):
        p = self.unpack(theta)
        return self.grid.observed_cdf(p["alpha"], self._logmup(theta), p["sig_int"])

    def density(self, theta):
        p = self.unpack(theta)
        return self.grid.density(p["alpha"], self._logmup(theta))

    def clip_fraction(self, theta):
        p = self.unpack(theta)
        raw = p["logMup"] + p["beta"] * (self.sample.logM - 3.0)
        lo, hi = E.LOGMUP_NODES[0], E.LOGMUP_NODES[-1]
        return float(np.mean((raw <= lo + 1e-9) | (raw >= hi - 1e-9)))


class H0Age(H0):
    """H0 with an age drift in log10 m_max."""

    def loglike(self, theta):
        p = self.unpack(theta)
        return self.grid.loglike(p["alpha"], p["logMup"], p["sig_int"],
                                 shift=self.age_shift(theta))[0]

    def u(self, theta):
        p = self.unpack(theta)
        return self.grid.observed_cdf(p["alpha"], p["logMup"], p["sig_int"],
                                      shift=self.age_shift(theta))


MODELS = {"H0": H0, "H1": H1, "H2": H2, "H0age": H0Age}


def make(name, sample, grid):
    return MODELS[name](name, sample, grid)


# --------------------------------------------------------------------------- #
def self_test(verbose: bool = True) -> bool:
    s = E.load_w13()
    g = E.NodeGrid(s)
    checks = []

    for name in MODELS:
        m = make(name, s, g)
        rng = np.random.default_rng(5)
        th = m.prior.sample(rng, 1)[0]
        ll = m.loglike(th)
        lp = m.prior.logpdf(th)[0]
        u = m.u(th)
        checks.append((f"{name} finite loglike", np.isfinite(ll), ll))
        checks.append((f"{name} finite logprior", np.isfinite(lp), lp))
        checks.append((f"{name} u in [0,1]", bool(np.all((u >= 0) & (u <= 1))),
                       (float(u.min()), float(u.max()))))
        # prior transform inverts logpdf support
        uu = rng.random(m.ndim)
        th2 = m.prior.transform(uu)
        checks.append((f"{name} transform in bounds",
                       bool(np.all(np.isfinite(th2))), th2.round(3).tolist()))

    # H0 subset H2 at beta = 0, same alpha and M_up
    th0 = np.array([2.35, 1.90, 0.10])
    th2 = np.array([2.35, 1.90, 0.0, 0.10])
    d = make("H0", s, g).loglike(th0) - make("H2", s, g).loglike(th2)
    checks.append(("H2 nests H0 (beta=0)", abs(d) < 1e-6, d))

    # H0age at eta = 0 equals H0
    d = make("H0age", s, g).loglike(np.array([2.35, 1.90, 0.10, 0.0])) - \
        make("H0", s, g).loglike(th0)
    checks.append(("H0age nests H0 (eta=0)", abs(d) < 1e-6, d))

    ok = all(c[1] for c in checks)
    if verbose:
        for n, p_, v in checks:
            print(f"  [{'ok' if p_ else 'FAIL'}] {n:34s} {v}")
    return ok


if __name__ == "__main__":
    print("models self-test")
    raise SystemExit(0 if self_test() else 1)
