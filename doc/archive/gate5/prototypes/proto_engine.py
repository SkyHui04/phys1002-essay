"""Prototype: cloud sampling speed with ParamIMF + reproduction of the accepted PIT.

Step 1: time one 5e5-cluster cloud.
Step 2: build a binned conditional density p(logm|logM) with a per-cluster
        Gaussian mass kernel, and check the implied u values against
        pit_core.KernelCDF (median u should be 0.235, Delta 0.079).
"""
import sys, time
from pathlib import Path
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "coding" / "core"))
sys.path.insert(0, str(ROOT / "coding" / "gate2"))
sys.path.insert(0, str(ROOT / "temp"))
import imf, pit_core
from proto_imf import ParamIMF

N_MIN, N_MAX, BETA = 10.0, 1.0e6, 2.0


def sample_cloud(pimf, n_clusters, seed=20261110, chunk=200_000):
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
        off = np.concatenate(([0], np.cumsum(ns)[:-1]))
        ms.append(np.add.reduceat(stars.astype(np.float64), off))
        mxs.append(np.maximum.reduceat(stars, off).astype(np.float64))
    return np.concatenate(ms), np.concatenate(mxs)


class CondGrid:
    """p(logm | logM_obs) from a joint histogram, with a per-cluster M kernel."""

    def __init__(self, mass, mmax, logM_edges, logm_edges):
        self.lMe, self.lme = logM_edges, logm_edges
        self.hist, _, _ = np.histogram2d(np.log10(mass), np.log10(mmax),
                                         bins=(logM_edges, logm_edges))
        self.lM = 0.5 * (logM_edges[1:] + logM_edges[:-1])
        self.lm = 0.5 * (logm_edges[1:] + logm_edges[:-1])
        self.dM = np.diff(logM_edges)[0]
        self.dm = np.diff(logm_edges)[0]

    def _kernel(self, x, grid, sigma):
        d = (grid[:, None] - x[None, :]) / sigma
        K = np.exp(-0.5 * d ** 2)
        edge = 0.5 * (grid[-1] - grid[0])
        return K

    def logpdf(self, logM_obs, logm_obs, sigma_M, sigma_m):
        """Joint density convolved with per-cluster errors, conditioned on M_obs."""
        logM_obs = np.atleast_1d(np.asarray(logM_obs, float))
        logm_obs = np.broadcast_to(np.asarray(logm_obs, float), logM_obs.shape)
        sigma_M = np.broadcast_to(np.asarray(sigma_M, float), logM_obs.shape)
        sigma_m = np.broadcast_to(np.asarray(sigma_m, float), logM_obs.shape)
        out = np.empty(logM_obs.size)
        for i in range(logM_obs.size):
            KM = np.exp(-0.5 * ((self.lM[:, None] - logM_obs[i]) / sigma_M[i]) ** 2)
            pM = KM @ self.hist                     # (nM, nm) joint at M_obs
            norm = pM.sum(axis=1, keepdims=True)
            cond = pM / np.maximum(norm, 1e-300)    # p(logm | M_obs) per M row
            Km = np.exp(-0.5 * ((self.lm[:, None] - logm_obs[i]) / sigma_m[i]) ** 2)
            dens = cond @ Km                        # per M row density at m_obs
            w = KM.sum(axis=0)                      # marginal weight over M
            out[i] = float((w @ dens) / w.sum())
        return out


if __name__ == "__main__":
    pimf = ParamIMF(2.35, 150.0)
    t0 = time.time()
    mass, mmax = sample_cloud(pimf, 500_000)
    print(f"cloud 5e5: {time.time()-t0:.1f}s  M range {mass.min():.1f}-{mass.max():.1f}")

    d = np.load(pit_core.CACHE / "rs_cloud_kroupa2002.npz")
    print("cached cloud diff:", np.max(np.abs(d["mass"] - mass)),
          np.max(np.abs(d["mmax"] - mmax)))

    rows, mecl, mmax_obs, low = pit_core.load_primary()
    # per-cluster m_max error: mean of the two quoted magnitudes, in dex
    sig_m = []
    for r in rows:
        lo, hi = pit_core.float_or_nan(r["m_max_err_lo"]), pit_core.float_or_nan(r["m_max_err_hi"])
        mx = float(r["m_max"])
        s = 0.5 * (np.nan_to_num(lo) + np.nan_to_num(hi)) / mx
        sig_m.append(max(s, 1e-3))
    sig_m = np.array(sig_m)
    sig_M = np.array([np.log10(1 + 0.5 * ((pit_core.float_or_nan(r["M_ecl_err_lo"]) or 0)
                                          + (pit_core.float_or_nan(r["M_ecl_err_hi"]) or 0))
                          / float(r["M_ecl"])) for r in rows])

    grid = CondGrid(mass, mmax, np.linspace(0.4, 6.0, 201), np.linspace(-1.0, 2.45, 81))
    F = pit_core.KernelCDF(mass, mmax)
    u = F(mecl, mmax_obs)
    print("KernelCDF  median u", round(float(np.median(u)), 4),
          "Delta", round(float(np.median(u[mecl > 1e3])), 4))

    # numeric CDF from CondGrid: integrate the density over logm
    lm = np.log10(mmax_obs)
    # conditional cdf at observed m: cumulative of cond density
    tot = np.empty(len(mecl)); below = np.empty(len(mecl))
    for i in range(len(mecl)):
        KM = np.exp(-0.5 * ((grid.lM - np.log10(mecl[i])) / max(sig_M[i], 0.02)) ** 2)
        pM = KM @ grid.hist
        cond = pM / np.maximum(pM.sum(axis=1, keepdims=True), 1e-300)
        cdfm = np.cumsum(cond, axis=1)
        cdfm = (cdfm - 0.5 * cond) / np.maximum(cond.sum(axis=1, keepdims=True), 1e-300)
        cdf_m = cdfm @ np.ones_like(grid.lm)  # placeholder
        # interpolate each row at lm[i]
        per_row = np.array([np.interp(lm[i], grid.lm, cdfm[k]) for k in range(len(grid.lM))])
        below[i] = (KM @ per_row) / KM.sum()
    print("CondGrid   median u", round(float(np.median(below)), 4),
          "Delta", round(float(np.median(below[mecl > 1e3])), 4))
    print("max |u_grid - u_kernel|", round(float(np.max(np.abs(below - u))), 4))
    print("corr", round(float(np.corrcoef(below, u)[0, 1]), 5))
