#!/usr/bin/env python3
"""
Gate 5 likelihood engine: conditional densities of m_max given M_ecl.

The accepted test needs F(m_max | M_ecl) at 125 points. A sampler needs
p(m_max | M_ecl, theta) for thousands of theta. Re-running the Monte Carlo for
every theta is affordable (5 s per cloud) but not inside a nested sampler, so
the theta dependence is tabulated on a node grid and interpolated.

Design
------
1. Node grid in (alpha_high, log10 M_up): 5 x 13 nodes, 5e5 clusters each,
   common random numbers (`imf_param.sample_cloud` uses one seed, so every node
   draws the same N and the same uniforms -- this is what makes the
   interpolated log-likelihood smooth rather than noisy).
2. For each node and each observed cluster, store
   D[i, j] = p(log10 m_j | log10 M_ecl,i) on a 160-point log m grid, after
   marginalising the joint density over that cluster's M_ecl error:
       D = (K_M @ hist) / rowsum,   K_M[i, k] = N(logM_k; logM_i, sigma_i)
   This is the same conditioning as `pit_core.KernelCDF`, with a per-cluster
   bandwidth instead of the single 0.249 dex.
3. Evaluate at arbitrary theta by interpolating the densities linearly over the
   four surrounding nodes, renormalising, and applying the m_max measurement
   kernel analytically:
       p_i = sum_j D_ij N(y_i; y_j, sigma_y,i^2 + sigma_int^2) dlogm.

At (2.35, 150) with the published global bandwidth this reproduces the
published PIT to 6e-3 in u; see gate5_validate.py.
"""

from __future__ import annotations

import sys
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np
from scipy.special import ndtr

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import _paths  # noqa: F401,E402

import pit_core  # noqa: E402
from imf_param import ParamIMF, sample_cloud  # noqa: E402

ROOT = Path(__file__).resolve().parents[2]
CACHE = ROOT / "results" / "cache"
OUT = ROOT / "results" / "gate5"
for _d in (CACHE, OUT):
    _d.mkdir(parents=True, exist_ok=True)

# --- node grid ------------------------------------------------------------- #
# 0.0875 dex in alpha: linear interpolation error is second order in the step,
# and the alpha direction is the most non-linear one (it moves the high-mass
# tail exponentially). 0.175 left ~2 log units of error in the rejected region
# and ~1 in the posterior-relevant one.
ALPHA_NODES = np.linspace(2.000, 2.700, 9)
# 0.05 dex spacing, plus the canonical 150 M_sun so V1 can be exact.
# The floor is 0.70 (5 M_sun), well below the prior on the *base* log M_up
# (1.30), because H2's implied per-cluster log M_up = base + beta*(logM - 3)
# reaches down to ~1.0 for the lowest-mass clusters. The grid must cover the
# values the model implies, not just the values the prior samples: with the
# floor at 1.30, 20-40% of clusters sat on the boundary and H2's evidence was
# a lower bound of unknown size.
LOGMUP_FLOOR = 0.70
LOGMUP_NODES = np.unique(np.round(np.concatenate([
    np.arange(LOGMUP_FLOOR, 2.501, 0.05), [np.log10(150.0)]]), 6))
N_SIM = 500_000
SEED = 20261110                                       # = gate2/baseline.py

# --- log m grid ------------------------------------------------------------ #
LOGM_EDGES = (-1.10, 2.60)
N_LOGM = 160
LOGM = 0.5 * (np.linspace(*LOGM_EDGES, N_LOGM + 1)[1:]
              + np.linspace(*LOGM_EDGES, N_LOGM + 1)[:-1])
DLOGM = (LOGM_EDGES[1] - LOGM_EDGES[0]) / N_LOGM

# --- log M grid (histogram only) ------------------------------------------- #
LOGM_EDGES_GRID = (0.20, 6.20)
N_LOGM_GRID = 240
LOGM_GRID = 0.5 * (np.linspace(*LOGM_EDGES_GRID, N_LOGM_GRID + 1)[1:]
                   + np.linspace(*LOGM_EDGES_GRID, N_LOGM_GRID + 1)[:-1])

PUBLISHED_BW = pit_core.DEFAULT_BW                    # 0.249 dex


# --------------------------------------------------------------------------- #
# data
# --------------------------------------------------------------------------- #
@dataclass
class Sample:
    """One catalogue, with everything the likelihood needs."""

    name: str
    logM: np.ndarray
    logm: np.ndarray
    sig_m: np.ndarray
    sig_M: np.ndarray
    age: np.ndarray
    mecl: np.ndarray
    mmax: np.ndarray
    low_error: np.ndarray = field(default=None)
    meta: dict = field(default_factory=dict)
    uid: np.ndarray | None = None

    def __len__(self):
        return len(self.logM)

    def subset(self, mask):
        return Sample(self.name, self.logM[mask], self.logm[mask], self.sig_m[mask],
                      self.sig_M[mask], self.age[mask], self.mecl[mask],
                      self.mmax[mask],
                      None if self.low_error is None else self.low_error[mask],
                      self.meta, None if self.uid is None else self.uid[mask])


def _sym_error_dex(lo, hi, value):
    """Average of the two quoted error magnitudes, converted to dex."""
    lo, hi = pit_core.float_or_nan(lo), pit_core.float_or_nan(hi)
    if not (np.isfinite(lo) or np.isfinite(hi)):
        return np.nan
    return 0.5 * (np.nan_to_num(lo) + np.nan_to_num(hi)) / value / np.log(10.0)


def load_w13(min_age=None, max_age=None):
    """The 125 Weidner+2013 clusters with per-cluster m_max errors."""
    rows, mecl, mmax, low = pit_core.load_primary()
    keep, logM, logm, sig_m, sig_M, age = [], [], [], [], [], []
    for k, r in enumerate(rows):
        sm = _sym_error_dex(r["m_max_err_lo"], r["m_max_err_hi"], float(r["m_max"]))
        if not np.isfinite(sm):
            continue
        t = pit_core.float_or_nan(r["age_hi"])
        if not np.isfinite(t):
            continue
        keep.append(k)
        M = float(r["M_ecl"])
        logM.append(np.log10(M))
        logm.append(np.log10(float(r["m_max"])))
        sig_m.append(max(sm, 0.02))
        rel = 0.5 * (np.nan_to_num(pit_core.float_or_nan(r["M_ecl_err_lo"]))
                     + np.nan_to_num(pit_core.float_or_nan(r["M_ecl_err_hi"]))) / M
        sig_M.append(max(np.log10(1.0 + rel), 0.02))
        age.append(t)
    keep = np.array(keep)
    s = Sample("Weidner2013", np.array(logM), np.array(logm), np.array(sig_m),
               np.array(sig_M), np.array(age), np.array(mecl)[keep],
               np.array(mmax)[keep], low[keep],
               dict(n_rows=len(rows), n_used=len(keep)),
               np.array([rows[i]["uid"] for i in keep]))
    if min_age is not None:
        s = s.subset(s.age >= min_age)
    if max_age is not None:
        s = s.subset(s.age <= max_age)
    return s


def load_mc():
    """M&C 2008: no per-cluster errors, no ages. Robustness only.

    sigma_M comes from the star count (Poisson): 1/sqrt(N). sigma_m is a single
    shared dispersion fitted by the model, so it is returned as NaN and handled
    by the caller.
    """
    rows = pit_core.load_catalogue("MaschbergerClarke2008")
    mecl = np.array([float(r["M_ecl"]) for r in rows])
    mmax = np.array([float(r["m_max"]) for r in rows])
    n = np.array([pit_core.float_or_nan(r["n_stars"]) for r in rows])
    n = np.where(np.isfinite(n) & (n > 0), n, np.nan)
    sig_M = np.where(np.isfinite(n), np.maximum(1.0 / np.sqrt(n), 0.02), PUBLISHED_BW)
    return Sample("MaschbergerClarke2008", np.log10(mecl), np.log10(mmax),
                  np.full(len(mecl), np.nan), sig_M, np.full(len(mecl), np.nan),
                  mecl, mmax, np.zeros(len(mecl), bool), dict(n_rows=len(rows)))


# --------------------------------------------------------------------------- #
# node grid
# --------------------------------------------------------------------------- #
def _axis_weights(nodes, x):
    """Index and fraction along one node axis; exact at nodes, no division by 0."""
    nodes = np.asarray(nodes, float)
    if len(nodes) == 1:
        return np.zeros(x.shape, int), np.zeros(x.shape, float)
    i = np.clip(np.searchsorted(nodes, x) - 1, 0, len(nodes) - 2)
    t = np.clip((x - nodes[i]) / (nodes[i + 1] - nodes[i]), 0.0, 1.0)
    return i, t


class NodeGrid:
    """Tabulated p(log m | log M_obs, alpha, M_up) for a fixed sample."""

    def __init__(self, sample: Sample, n_sim: int = N_SIM, seed: int = SEED,
                 alpha_nodes=ALPHA_NODES, logmup_nodes=LOGMUP_NODES,
                 sig_M_override: float | None = None):
        self.sample = sample
        self.alpha_nodes = np.asarray(alpha_nodes, float)
        self.logmup_nodes = np.asarray(logmup_nodes, float)
        self.n_sim, self.seed = n_sim, seed
        self.sig_M_override = sig_M_override
        self.sig_M = (np.full(len(sample), sig_M_override) if sig_M_override
                      else sample.sig_M)
        self.D = self._build()

    # -- construction ------------------------------------------------------- #
    def _build(self):
        cache = self._cache_path()
        if cache.exists():
            d = np.load(cache)
            if (np.allclose(d["alpha_nodes"], self.alpha_nodes)
                    and np.allclose(d["logmup_nodes"], self.logmup_nodes)
                    and d["D"].shape[2] == len(self.sample)):
                return d["D"]

        edges = np.linspace(*LOGM_EDGES, N_LOGM + 1)
        m_edges = np.linspace(*LOGM_EDGES_GRID, N_LOGM_GRID + 1)
        D = np.empty((len(self.alpha_nodes), len(self.logmup_nodes),
                      len(self.sample), N_LOGM), np.float32)
        for i, a in enumerate(self.alpha_nodes):
            for j, u in enumerate(self.logmup_nodes):
                mass, mmax = sample_cloud(ParamIMF(a, 10 ** u), self.n_sim, seed=self.seed)
                D[i, j] = self._conditional(mass, mmax, edges, m_edges)
        np.savez_compressed(cache, D=D, alpha_nodes=self.alpha_nodes,
                            logmup_nodes=self.logmup_nodes,
                            sig_M=self.sig_M, logm=LOGM)
        return D

    def _cache_path(self):
        tag = (f"bayes_nodes_n{self.n_sim}_a{len(self.alpha_nodes)}"
               f"_u{len(self.logmup_nodes)}_{self._data_tag()}")
        if self.sig_M_override is not None:
            tag += f"_bw{self.sig_M_override:.3f}"
        return CACHE / f"{tag}.npz"

    def _data_tag(self):
        """Short hash of the conditioning data, so samples never share a cache."""
        import hashlib
        h = hashlib.sha1(np.round(np.c_[self.sample.logM, self.sample.logm,
                                        self.sig_M], 8).tobytes()).hexdigest()[:10]
        return f"{self.sample.name[:4]}{len(self.sample)}x{h}"

    def _conditional(self, mass, mmax, edges, m_edges):
        """p(log m | log M_obs) for every cluster, normalised over the m grid."""
        hist, _, _ = np.histogram2d(np.log10(mass), np.log10(mmax),
                                    bins=(m_edges, edges))
        K = np.exp(-0.5 * ((LOGM_GRID[None, :] - self.sample.logM[:, None])
                           / self.sig_M[:, None]) ** 2)
        p = K @ hist
        return (p / np.maximum(p.sum(axis=1, keepdims=True), 1e-300)).astype(np.float32)

    # -- interpolation ------------------------------------------------------ #
    def subset(self, mask):
        """A view on the same tabulated grid, restricted to a subset of clusters.

        The conditional density of cluster i does not depend on which other
        clusters are in the sample, so the age cut / mass split / low_error
        split reuse one cache instead of rebuilding 130 clouds each time.
        """
        new = object.__new__(NodeGrid)
        new.sample = self.sample.subset(mask)
        new.alpha_nodes = self.alpha_nodes
        new.logmup_nodes = self.logmup_nodes
        new.n_sim, new.seed = self.n_sim, self.seed
        new.sig_M_override = self.sig_M_override
        new.sig_M = self.sig_M[mask]
        new.D = np.ascontiguousarray(self.D[:, :, mask, :])
        return new

    def _weights(self, alpha, logmup):
        """Bilinear indices/weights on the node grid, clipped to its edges."""
        n = len(self.sample)
        a = np.broadcast_to(np.asarray(alpha, float), (n,))
        u = np.broadcast_to(np.asarray(logmup, float), (n,))
        ia, ta = _axis_weights(self.alpha_nodes, a)
        iu, tu = _axis_weights(self.logmup_nodes, u)
        return ia, iu, ta, tu

    def density(self, alpha, logmup, cutoff=True):
        """p(log m | log M_obs) at arbitrary (alpha, M_up), rows normalised.

        Arithmetic interpolation of densities: geometric interpolation would
        zero every bin above the lower node's truncation mass, which is wrong
        for the intermediate model. The physical truncation is then imposed
        exactly, D = 0 for m > M_up.
        """
        ia, iu, ta, tu = self._weights(alpha, logmup)
        idx = np.arange(len(self.sample))
        na, nu = len(self.alpha_nodes), len(self.logmup_nodes)
        D = np.zeros((len(self.sample), N_LOGM), float)
        for da, wa in ((0, 1 - ta), (1, ta)):
            for du, wu in ((0, 1 - tu), (1, tu)):
                w = (wa * wu)[:, None]
                D += w * self.D[np.minimum(ia + da, na - 1),
                                np.minimum(iu + du, nu - 1), idx]
        if cutoff:
            up = np.broadcast_to(np.asarray(logmup, float), (len(D),))
            D = np.where(LOGM[None, :] <= up[:, None], D, 0.0)
        return D / np.maximum(D.sum(axis=1, keepdims=True), 1e-300)

    # -- likelihood pieces -------------------------------------------------- #
    def kernel(self, sig_int, shift=None, sig_m=None):
        """Gaussian measurement kernel on the log m grid, one row per cluster."""
        s = np.asarray(self.sample.sig_m if sig_m is None else sig_m, float)
        stot = np.sqrt(s ** 2 + sig_int ** 2)
        centre = self.sample.logm if shift is None else self.sample.logm + shift
        return np.exp(-0.5 * ((LOGM[None, :] - centre[:, None]) / stot[:, None]) ** 2) \
            / (stot[:, None] * np.sqrt(2 * np.pi))

    def with_sample(self, sample):
        """The same tabulated grid with different observed y.

        The node densities depend only on (log M, sigma_M), so a synthetic
        replicate can reuse the cache and swap the y column. Anything that
        reads observations must go through `self.sample`; without this hook a
        recovery fit silently fits the *real* catalogue (all three truth sets
        then return the real-data MAP).
        """
        if len(sample) != len(self.sample):
            raise ValueError("with_sample needs the same number of clusters")
        if (not np.array_equal(sample.logM, self.sample.logM)
                or not np.array_equal(sample.sig_M, self.sample.sig_M)):
            raise ValueError("with_sample needs unchanged cluster masses and errors")
        new = object.__new__(NodeGrid)
        new.sample = sample
        new.alpha_nodes = self.alpha_nodes
        new.logmup_nodes = self.logmup_nodes
        new.n_sim, new.seed = self.n_sim, self.seed
        new.sig_M_override = self.sig_M_override
        new.sig_M = self.sig_M
        new.D = self.D
        return new

    def loglike(self, alpha, logmup, sig_int, shift=None):
        """ln L. The stored density is probability mass per bin, and the kernel
        is a normalised density, so sum_j q_j K_j is already the predictive
        density at the observation: no extra dlogm factor (multiplying by it
        would shift ln L by -n*log(dlogm), a theta-independent constant that
        would nevertheless corrupt every Bayes factor against H1)."""
        D = self.density(alpha, logmup)
        K = self.kernel(sig_int, shift)
        p = np.sum(D * K, axis=1)
        return float(np.sum(np.log(np.maximum(p, 1e-300)))), p

    def sample_mmax(self, alpha, logmup, rng):
        """Draw log10(m_max) for every cluster from p(m_max | M_obs, theta).

        Returns log10 of the mass, matching `sample.logm` (the engine works in
        log space throughout; taking log10 again is the classic double-log bug).
        """
        D = self.density(alpha, logmup)
        c = np.cumsum(D, axis=1)
        c /= np.maximum(c[:, -1:], 1e-300)
        u = rng.random(len(D))
        idx = np.clip((c < u[:, None]).sum(axis=1), 1, N_LOGM - 1)
        rows = np.arange(len(D))
        lo, hi = c[rows, idx - 1], c[rows, idx]
        w = np.clip((u - lo) / np.maximum(hi - lo, 1e-300), 0, 1)
        return LOGM[idx - 1] + w * (LOGM[idx] - LOGM[idx - 1])

    def cdf(self, alpha, logmup, logm=None):
        """F(m_max | M_obs) at the observed m_max, no m_max measurement error.

        `logm` overrides the evaluation point (the age model shifts it).
        """
        D = self.density(alpha, logmup)
        y = self.sample.logm if logm is None else np.asarray(logm, float)
        c = np.cumsum(D, axis=1) - 0.5 * D
        out = np.empty(len(D))
        idx = np.clip(np.searchsorted(LOGM, y) - 1, 0, N_LOGM - 2)
        rows = np.arange(len(D))
        x0, x1 = LOGM[idx], LOGM[idx + 1]
        y0, y1 = c[rows, idx], c[rows, idx + 1]
        w = np.clip((y - x0) / (x1 - x0), 0, 1)
        out[:] = y0 + w * (y1 - y0)
        return np.clip(out, 0.0, 1.0)

    def observed_cdf(self, alpha, logmup, sig_int, shift=None):
        """CDF of the same Gaussian mixture used by the likelihood."""
        centre = self.sample.logm if shift is None else self.sample.logm + shift
        sigma = np.hypot(self.sample.sig_m, sig_int)
        z = (centre[:, None] - LOGM[None, :]) / sigma[:, None]
        return np.clip(np.sum(self.density(alpha, logmup) * ndtr(z), axis=1), 0, 1)


# --------------------------------------------------------------------------- #
# sorted sampling (H1) -- no Monte Carlo
# --------------------------------------------------------------------------- #
GH_X, GH_W = np.polynomial.hermite_e.hermegauss(40)
GH_W = GH_W / GH_W.sum()


def h1_loglike(sample: Sample, alpha, m_up, sig_int, shift=None, sig_m=None,
               sig_M=None):
    """H1: deterministic m_max = sorted relation, marginalised over M error."""
    p = ParamIMF(alpha, m_up)
    s = np.asarray(sample.sig_m if sig_m is None else sig_m, float)
    sM = np.asarray(sample.sig_M if sig_M is None else sig_M, float)
    stot = np.sqrt(s ** 2 + sig_int ** 2)
    centre = sample.logm if shift is None else sample.logm + shift

    Mt = sample.logM[:, None] + sM[:, None] * GH_X[None, :]
    ms = np.log10(p.sorted_mmax(10 ** Mt))
    dens = GH_W[None, :] * np.exp(-0.5 * ((centre[:, None] - ms) / stot[:, None]) ** 2)
    p_i = dens.sum(axis=1) / (stot * np.sqrt(2 * np.pi))
    return float(np.sum(np.log(np.maximum(p_i, 1e-300)))), p_i


def h1_cdf(sample: Sample, alpha, m_up, shift=None, sig_M=None, sig_int=0.0):
    """CDF of the sorted relation convolved with the likelihood's scatter."""
    p = ParamIMF(alpha, m_up)
    sM = np.asarray(sample.sig_M if sig_M is None else sig_M, float)
    centre = sample.logm if shift is None else sample.logm + shift
    Mt = sample.logM[:, None] + sM[:, None] * GH_X[None, :]
    ms = np.log10(p.sorted_mmax(10 ** Mt))
    stot = np.hypot(sample.sig_m, sig_int)
    val = (GH_W[None, :] * ndtr((centre[:, None] - ms) / stot[:, None])).sum(axis=1)
    return np.clip(val, 0.0, 1.0)


# --------------------------------------------------------------------------- #
def self_test(verbose: bool = True) -> bool:
    s = load_w13()
    g = NodeGrid(s)
    checks = [("125 clusters", len(s) == 125, len(s)),
              ("node tensor", g.D.shape == (len(ALPHA_NODES), len(LOGMUP_NODES), 125, N_LOGM),
               g.D.shape),
              ("rows normalised", bool(np.allclose(g.D.sum(axis=-1), 1.0, atol=1e-5)),
               float(np.max(np.abs(g.D.sum(axis=-1) - 1.0))))]
    ok = all(c[1] for c in checks)
    if verbose:
        for n, p_, v in checks:
            print(f"  [{'ok' if p_ else 'FAIL'}] {n:20s} {v}")
    return ok


if __name__ == "__main__":
    print("engine self-test (builds the node grid on first run)")
    raise SystemExit(0 if self_test() else 1)
