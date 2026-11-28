#!/usr/bin/env python3
"""
Cluster-inclusion selection model for the m_max -- M_ecl compilation.

The statistics are pre-registered in doc/gate3-preregistration.md. This module
only implements them; it makes no choices that are not written down there.

Notation
--------
    x_q = log10(q)                     q in {m_max, M_ecl, age, distance}
    z_q = (x_q - mu_q) / s_q           fixed a priori, see STANDARDISATION
    P_sel(z) = sigmoid(a . z)          logistic cluster-inclusion probability

Likelihood for cluster i, with (t_i, d_i) treated as fixed covariates:

    ln L_i = ln P_sel(z_i) + ln p0(m_i | M_i) - ln Z_i
    Z_i    = int int P_sel p0(m|M) xi(M) dlogM dlogm

Z_i is what makes selection compete with the sampling model. Note the
consequence proved in the pre-registration: if P_sel does not depend on m_max,
then P_sel is constant in the integral and cancels, so the conditional law of
m_max given M_ecl is untouched.
"""

from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np

import imf
import pit_core

# Fixed before seeing the fit (pre-registration §4).
STANDARDISATION = {
    "m": (1.5, 0.5),    # 30 M_sun, 0.5 dex
    "M": (2.5, 1.0),    # 316 M_sun, 1 dex
    "t": (1.0, 0.5),    # 10 Myr, 0.5 dex
    "d": (0.0, 0.5),    # 1 kpc, 0.5 dex
}

# model name -> free coefficients (a0 always present)
MODELS = {
    "M0": (),
    "M1": ("am",),
    "M2": ("am", "aM", "amM"),
    "M3": ("am", "aM", "amM", "at", "ad", "amt", "amd"),
}

COEFF_ORDER = ("a0", "am", "aM", "amM", "at", "ad", "amt", "amd")


def z(name: str, x):
    mu, s = STANDARDISATION[name]
    return (np.asarray(x, float) - mu) / s


# --------------------------------------------------------------------------- #
# grid representation of the unselected cloud
# --------------------------------------------------------------------------- #
class CloudGrid:
    """p0(log m_max | log M_ecl) and F0 on a grid, from the cached RS cloud.

    The conditional kernel is Gaussian in log M_ecl with bandwidth bw, matching
    coding/gate2/baseline.py and the accepted PIT test. Binning log M_ecl at 0.03 dex
    is far below the kernel width, so binning is a numerical device only.
    """

    def __init__(self, variant=imf.DEFAULT, bw=pit_core.DEFAULT_BW,
                 logM_edges=(0.4, 6.0), nm=200,
                 logm_edges=(-1.0, 2.45), nmax=80):
        mass, mmax = pit_core.get_simulation(variant)
        self.variant, self.bw = variant, bw
        self.logM_edges = np.linspace(*logM_edges, nm + 1)
        self.logM = 0.5 * (self.logM_edges[1:] + self.logM_edges[:-1])
        self.logm_edges = np.linspace(*logm_edges, nmax + 1)
        self.logm = 0.5 * (self.logm_edges[1:] + self.logm_edges[:-1])

        lM = np.log10(np.asarray(mass, float))
        lm = np.log10(np.asarray(mmax, float))
        ok = ((lM >= logM_edges[0]) & (lM <= logM_edges[1])
              & (lm >= logm_edges[0]) & (lm <= logm_edges[1]))
        lM, lm = lM[ok], lm[ok]

        hist, _, _ = np.histogram2d(lM, lm, bins=(self.logM_edges, self.logm_edges))
        self.count = hist.sum(axis=1)
        tot = np.maximum(hist.sum(axis=1), 1e-12)

        # Gaussian kernel in log M_ecl, applied row-wise. K[k, b] is the weight
        # of single-star bin b on conditional grid node k.
        dM = self.logM[:, None] - self.logM[None, :]
        K = np.exp(-0.5 * (dM / bw) ** 2)
        K /= K.sum(axis=1, keepdims=True)
        self.K = K                                   # (nM, nM)
        pdf = K @ hist                               # (nM, nmax) counts

        # F at grid *nodes* (bin centres), not at bin edges: the previous
        # version used the upper edge, which biased F0 up by half a bin and
        # made Delta_obs read 0.117 instead of 0.079.
        before = np.cumsum(pdf, axis=1) - pdf
        self.cdf = np.clip((before + 0.5 * pdf) / np.maximum(pdf.sum(axis=1,
                                                                  keepdims=True), 1e-12),
                           0.0, 1.0)
        # density per dex, from the same bin counts (consistent with the cdf)
        self.pdf = pdf / (np.maximum(pdf.sum(axis=1, keepdims=True), 1e-12)
                          * np.diff(self.logm_edges))

    # -- evaluation -------------------------------------------------------- #
    def _spline(self):
        """Cubic spline of log p0 so the likelihood is differentiable (MCMC)."""
        if getattr(self, "_spl", None) is None:
            from scipy.interpolate import RectBivariateSpline

            logp = np.log(np.maximum(self.pdf, 1e-12 * self.pdf.max()))
            self._spl = RectBivariateSpline(self.logM, self.logm, logp, kx=3, ky=3)
        return self._spl

    def cond_pdf(self, logM, logm):
        """p0(log m_max | log M_ecl) at arbitrary points, vectorised."""
        logM = np.atleast_1d(np.asarray(logM, float))
        logm = np.broadcast_to(np.asarray(logm, float), logM.shape)
        return np.exp(self._spline().ev(logM, logm))

    def _cdf_rows(self, logM):
        """Interpolate the already-conditional CDF rows at query log M_ecl.

        self.cdf[k] is F0(.|logM_k): the kernel has been applied when the grid
        was built. Re-applying it here (the first version did) smooths twice,
        pulls in low-mass clusters, and inflates the low-m_max tail by a factor
        of several -- which moved Delta_obs from 0.079 to 0.11.
        """
        logM = np.atleast_1d(np.asarray(logM, float))
        out = np.empty((len(logM), len(self.logm)))
        for j in range(len(self.logm)):
            out[:, j] = np.interp(logM, self.logM, self.cdf[:, j])
        return out

    def cond_cdf(self, logM, logm):
        """F0(m_max | M_ecl); agrees with KernelCDF to <2e-3."""
        logM = np.atleast_1d(np.asarray(logM, float))
        logm = np.broadcast_to(np.asarray(logm, float), logM.shape)
        cdf = self._cdf_rows(logM)
        out = np.empty(len(logM))
        for i in range(len(logM)):
            out[i] = np.interp(logm[i], self.logm, cdf[i], left=0.0, right=1.0)
        return np.clip(out, 0.0, 1.0)

    def u_from_m(self, logM, logm):
        return self.cond_cdf(logM, logm)

    def m_from_u(self, logM, u):
        """Invert F0: log m_max at quantile u, given log M_ecl."""
        logM = np.atleast_1d(np.asarray(logM, float))
        u = np.asarray(u, float)
        u = np.broadcast_to(u, (len(logM),) + ((u.size,) if u.ndim == 1 else u.shape[1:]))
        cdf = self._cdf_rows(logM)
        out = np.empty(u.shape)
        for i in range(len(logM)):
            out[i] = np.interp(u[i], cdf[i], self.logm, left=self.logm[0],
                               right=self.logm[-1])
        return out

    # -- cluster mass function --------------------------------------------- #
    def xi(self, kind="m2", masses=None):
        """xi(log M_ecl) normalised on the M grid. 'm2' is W13's N^-2."""
        logM = self.logM
        if kind == "m2":
            val = 10.0 ** (-logM)                   # dN/dlogM for dN/dM ~ M^-2
        elif kind == "flat":
            val = np.ones_like(logM)
        elif kind == "empirical":
            if masses is None:
                raise ValueError("empirical xi needs the observed masses")
            lm = np.log10(np.asarray(masses, float))
            val = np.exp(-0.5 * ((logM[:, None] - lm[None, :]) / 0.3) ** 2).sum(axis=1)
            val = val / val.sum(axis=0)
        else:
            raise ValueError(kind)
        val = np.asarray(val, float)
        val /= val.sum()
        return val

    @property
    def dlogM(self):
        return np.diff(self.logM_edges)[0]

    @property
    def dlogm(self):
        return np.diff(self.logm_edges)[0]


# --------------------------------------------------------------------------- #
# the selection function
# --------------------------------------------------------------------------- #
@dataclass
class Data:
    m_ecl: np.ndarray
    m_max: np.ndarray
    age: np.ndarray
    distance: np.ndarray
    logM: np.ndarray = field(init=False)
    logm: np.ndarray = field(init=False)

    def __post_init__(self):
        self.logM = np.log10(self.m_ecl)
        self.logm = np.log10(self.m_max)

    @classmethod
    def weidner2013(cls):
        rows, c = pit_core.load_columns("Weidner2013")
        return cls(c["m_ecl"], c["m_max"], c["age"], c["distance"])

    def __len__(self):
        return len(self.m_ecl)


def design(zm, zM, zt, zd, model):
    """Design matrix rows for the named model, columns in COEFF_ORDER."""
    cols = {"a0": np.ones_like(zm)}
    if "am" in model:
        cols["am"] = zm
    if "aM" in model:
        cols["aM"] = zM
    if "amM" in model:
        cols["amM"] = zm * zM
    if "at" in model:
        cols["at"] = zt
    if "ad" in model:
        cols["ad"] = zd
    if "amt" in model:
        cols["amt"] = zm * zt
    if "amd" in model:
        cols["amd"] = zm * zd
    return cols


def log_sigmoid(x):
    return -np.logaddexp(0.0, -np.asarray(x, float))


def lin(c, zm, zM, zt, zd):
    """Linear predictor a . z for coefficient dict c and broadcastable z arrays."""
    L = np.zeros(np.broadcast(zm, zM, zt, zd).shape, float)
    L += c["a0"]
    if "am" in c:
        L += c["am"] * zm
    if "aM" in c:
        L += c["aM"] * zM
    if "amM" in c:
        L += c["amM"] * zm * zM
    if "at" in c:
        L += c["at"] * zt
    if "ad" in c:
        L += c["ad"] * zd
    if "amt" in c:
        L += c["amt"] * zm * zt
    if "amd" in c:
        L += c["amd"] * zm * zd
    return L


class SelectionLikelihood:
    """ln L(a) for one model, one grid, one cluster mass function."""

    PER_CLUSTER = ("at", "ad", "amt", "amd")

    def __init__(self, data: Data, grid: CloudGrid, model="M2", xi="m2"):
        self.d, self.g, self.model = data, grid, model
        self.coeffs = ("a0",) + MODELS[model]
        self.xi = grid.xi(xi, data.m_ecl)
        # weights on the (logM, logm) grid, common to every cluster
        self.W = (self.xi[:, None] * grid.pdf) * grid.dlogM * grid.dlogm

        dist = np.where(np.isfinite(data.distance), data.distance, 1.0)
        self.zm = z("m", data.logm)
        self.zM = z("M", data.logM)
        self.zt = z("t", data.age)
        self.zd = np.where(np.isfinite(data.distance), z("d", dist), 0.0)

        self.lnp0 = np.log(np.maximum(grid.cond_pdf(data.logM, data.logm), 1e-300))
        self._Zm = z("m", grid.logm)[None, :]
        self._ZM = z("M", grid.logM)[:, None]

        # if selection depends on t or d, every cluster has its own Z_i
        self.per_cluster = any(c in self.PER_CLUSTER for c in self.coeffs)

    # -- linear predictor -------------------------------------------------- #
    _lin = staticmethod(lin)

    def loglike(self, a, return_parts=False):
        c = dict(zip(self.coeffs, a))
        li = self._lin(c, self.zm, self.zM, self.zt, self.zd)      # (nclus,)
        lnP = log_sigmoid(li)

        if self.per_cluster:
            Lg = self._lin(c, self._Zm, self._ZM,
                           self.zt[:, None, None], self.zd[:, None, None])
            Z = np.einsum("ikj,kj->i", np.exp(log_sigmoid(Lg)), self.W)
        else:
            Lg = self._lin(c, self._Zm, self._ZM, 0.0, 0.0)        # (nM, nm)
            Zg = (np.exp(log_sigmoid(Lg)) * self.W).sum(axis=1)    # (nM,)
            Z = np.interp(self.d.logM, self.g.logM, Zg)

        lnZ = np.log(np.maximum(Z, 1e-300))
        total = float(np.sum(lnP + self.lnp0 - lnZ))
        if return_parts:
            return total, lnP, lnZ
        return total


# --------------------------------------------------------------------------- #
# priors
# --------------------------------------------------------------------------- #
class Prior:
    """a0 ~ N(0, 2^2); every selection coefficient ~ N(0, tau^2), iid."""

    def __init__(self, model="M2", tau=1.0, a0_sd=2.0):
        self.model, self.tau = model, tau
        self.names = ("a0",) + MODELS[model]
        self.sd = np.array([a0_sd] + [tau] * len(MODELS[model]))

    def logpdf(self, a):
        a = np.atleast_2d(a)
        return (-0.5 * np.sum((a / self.sd) ** 2, axis=1)
                - np.sum(np.log(self.sd * np.sqrt(2 * np.pi))))

    def sample(self, rng, n):
        return rng.normal(0.0, self.sd, size=(n, len(self.sd)))


# --------------------------------------------------------------------------- #
# physical plausibility of a coefficient vector (pre-registration section 7)
# --------------------------------------------------------------------------- #
def physical_mask(a, model, lik=None, monotone=False):
    """Signs expected in pre-registration section 7.

    `monotone=True` additionally requires the implied threshold to be
    non-decreasing in m_max at every observed cluster. Without that condition
    the region still contains functions that *prefer* low m_max in rich or
    distant clusters, which is precisely the mechanism that can fake the
    deficit -- so sign alone is not sufficient to call a selection function a
    detection threshold. Both variants are reported, clearly labelled.
    """
    a = np.atleast_2d(a)
    c = {k: a[:, i] for i, k in enumerate(("a0",) + MODELS[model])}
    ok = np.ones(len(a), bool)
    if "am" in c:
        ok &= c["am"] > 0
    if "amM" in c:
        ok &= c["amM"] < 0
    for k in ("amt", "amd"):
        if k in c:
            ok &= c[k] < 0
    if monotone and lik is not None and "am" in c:
        ok &= slope_margin(lik, a) >= 0
    return ok


def slope_margin(lik, a):
    """min over observed clusters of d(logit)/d(z_m).

    Negative values mean selection *prefers* low m_max somewhere in the sample,
    i.e. the deficit is being absorbed by an inversion of the detection
    threshold rather than by a threshold. Reported, not imposed.
    """
    a = np.atleast_2d(a)
    c = {k: a[:, i] for i, k in enumerate(lik.coeffs)}
    if "am" not in c:
        return np.full(len(a), np.inf)
    slope = np.repeat(c["am"][:, None], len(lik.d), axis=1)
    if "amM" in c:
        slope = slope + c["amM"][:, None] * lik.zM[None, :]
    if "amt" in c:
        slope = slope + c["amt"][:, None] * lik.zt[None, :]
    if "amd" in c:
        slope = slope + c["amd"][:, None] * lik.zd[None, :]
    return slope.min(axis=1)

def u_quantiles_under_selection(lik: SelectionLikelihood, a, u_grid, subset=None):
    """Induced density of u = F0(m|M) for each cluster, given selection a.

    Because u = F0(m|M), the Jacobian cancels p0 exactly, so

        q(u | M_i)  proportional to  P_sel(m = Q(u|M_i), M_i).

    Returns the per-cluster q on `u_grid`, normalised, and the grid of m.
    """
    g = lik.g
    idx = np.arange(len(lik.d)) if subset is None else np.asarray(subset)
    M = lik.d.logM[idx]
    logm = g.m_from_u(M, u_grid)                       # (nsub, nu)
    L = lik._lin(dict(zip(lik.coeffs, a)),
                 z("m", logm), z("M", M)[:, None],
                 lik.zt[idx][:, None], lik.zd[idx][:, None])
    # Work in logs and subtract the row max: with tau=2 some prior draws push
    # every logit below -700, the logistic underflows to exactly 0 across the
    # whole u grid, and naive normalisation divides by zero. The induced
    # *shape* of q is still well defined.
    lq = log_sigmoid(L)
    lq -= lq.max(axis=1, keepdims=True)
    q = np.exp(lq)
    q /= q.mean(axis=1, keepdims=True)
    return q


def delta_predictive(lik, a, rng=None, subset=None, u_grid=None, n_draw=1):
    """Predictive Delta = median(u) over the selected clusters.

    Deterministic when rng is None: each cluster contributes its median u.
    With rng, each cluster draws n_draw u values, matching the noise of 55
    observed points.
    """
    if u_grid is None:
        u_grid = np.linspace(1e-4, 1 - 1e-4, 401)
    q = u_quantiles_under_selection(lik, a, u_grid, subset)
    q = q / q.sum(axis=1, keepdims=True)
    if rng is None:
        cdf = np.cumsum(q, axis=1)
        u_med = np.array([np.interp(0.5, cdf[i], u_grid) for i in range(len(cdf))])
        return float(np.median(u_med)), u_med
    idx = np.arange(q.shape[0]) if subset is None else np.asarray(subset)
    draws = np.empty((len(idx), n_draw))
    for i in range(len(idx)):
        draws[i] = np.interp(rng.random(n_draw), np.cumsum(q[i]), u_grid)
    return float(np.median(draws)), draws
