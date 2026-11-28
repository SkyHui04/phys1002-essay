#!/usr/bin/env python3
"""
Gate 3, step 4: posterior on the selection coefficients and Bayes factors.

Two evidences are computed for each model:

  lnZ        with the symmetric prior N(0, tau^2). This answers "do the data
             want *some* m_max-dependent selection term?" It is dominated by
             the prior width, so it is reported but not interpreted as support
             for selection.
  lnZ_phys   with the prior truncated to the signs pre-registered in section 7
             (a_m > 0, a_mM < 0, a_mt/a_md < 0), renormalised over that region.
             This is the quantity that decides whether a *detection threshold*
             can explain the deficit.

The distinction matters because the two can disagree by tens of log units.

Outputs
-------
results/gate3/selection_bf.csv          one row per (model, tau)
results/gate3/selection_posterior.csv   coefficient summaries
results/gate3/selection_chain.npz       thinned chains, for the figure and diagnostics
"""

from __future__ import annotations

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import _paths  # noqa: F401,E402  (puts coding/core on sys.path)

import csv
import time

import numpy as np
from scipy.optimize import minimize

import emcee
import pit_core
import selection as S

TAUS = (0.5, 1.0, 2.0)
SEED = 20261118
N_IS = 50_000
N_WALK, N_STEP, N_BURN = 32, 2_000, 800
U_GRID = np.linspace(1e-4, 1 - 1e-4, 401)


# --------------------------------------------------------------------------- #
# point estimates and evidence
# --------------------------------------------------------------------------- #
def neg_logpost(theta, lik, prior):
    lp = float(prior.logpdf(theta)[0])
    if not np.isfinite(lp):
        return 1e30
    return -(lik.loglike(theta) + lp)


def map_estimate(lik, prior, rng):
    best = None
    for _ in range(6):
        x0 = prior.sample(rng, 1)[0] * 0.3
        r = minimize(neg_logpost, x0, args=(lik, prior), method="Nelder-Mead",
                     options=dict(maxiter=4000, xatol=1e-6, fatol=1e-8))
        if best is None or r.fun < best.fun:
            best = r
    return best.x, -best.fun


def laplace_evidence(lik, prior, theta_map, logpost_map, h=1e-4):
    d = len(theta_map)
    H = np.zeros((d, d))
    for i in range(d):
        for j in range(i, d):
            ei, ej = np.zeros(d), np.zeros(d)
            ei[i] = ej[j] = h
            fpp = -neg_logpost(theta_map + ei + ej, lik, prior)
            fpm = -neg_logpost(theta_map + ei - ej, lik, prior)
            fmp = -neg_logpost(theta_map - ei + ej, lik, prior)
            fmm = -neg_logpost(theta_map - ei - ej, lik, prior)
            H[i, j] = H[j, i] = (fpp - fpm - fmp + fmm) / (4 * h * h)
    sign, logdet = np.linalg.slogdet(-H)
    if sign <= 0:
        return np.nan, H
    return logpost_map + 0.5 * d * np.log(2 * np.pi) - 0.5 * logdet, H


def is_evidence(lik, prior, chain, rng, n=N_IS):
    """log Z by importance sampling from a Gaussian fitted to the chain."""
    mu = chain.mean(axis=0)
    cov = np.cov(chain.T)
    cov += np.eye(len(mu)) * 1e-8
    L = np.linalg.cholesky(cov)
    z = rng.standard_normal((n, len(mu)))
    x = mu + z @ L.T
    logq = (-0.5 * np.sum(z ** 2, axis=1)
            - np.sum(np.log(np.diag(L))) - 0.5 * len(mu) * np.log(2 * np.pi))
    logf = np.array([lik.loglike(xi) + float(prior.logpdf(xi)[0]) for xi in x])
    lw = logf - logq
    mx = lw.max()
    w = np.exp(lw - mx)
    logz = mx + np.log(w.mean())
    ess = float(w.sum() ** 2 / np.sum(w ** 2))
    return logz, ess


def quadrature_evidence(lik, prior, model, tau, physical, n=25):
    """Grid quadrature; `physical` restricts to the pre-registered signs.

    For M1 and M2 this is cheap enough to be the reference value, and it removes
    any doubt about importance-sampling tails. The prior is renormalised over
    the allowed region, so the reported Bayes factor is against M0 with a
    properly normalised truncated prior.
    """
    names = ("a0",) + S.MODELS[model]
    ranges = []
    for name in names:
        if name == "a0":
            ranges.append(np.linspace(-6, 6, n))
        elif physical and name == "am":
            ranges.append(np.linspace(0, 5 * tau, n))
        elif physical and name in ("amM", "amt", "amd"):
            ranges.append(np.linspace(-5 * tau, 0, n))
        else:
            ranges.append(np.linspace(-5 * tau, 5 * tau, n))

    grids = np.meshgrid(*ranges, indexing="ij")
    A = np.c_[tuple(g.ravel() for g in grids)]
    vol = float(np.prod([r[1] - r[0] for r in ranges]))

    keep = np.ones(len(A), bool)
    if physical:
        keep = S.physical_mask(A, model)
        A = A[keep]
    lp = np.array([lik.loglike(x) for x in A]) + prior.logpdf(A)
    mx = lp.max()
    # No division by keep.mean(): the Riemann sum already runs only over the
    # allowed region, and the prior is Gaussian, so its mass in that region is
    # not the grid volume fraction. Dividing by the volume fraction inflates
    # Z by 1/P_region (a factor 2-7 here) and is wrong for any non-flat prior.
    return mx + np.log(np.exp(lp - mx).sum() * vol)


def run_emcee(lik, prior, theta_map, rng, nwalk=N_WALK, nstep=N_STEP, nburn=N_BURN):
    ndim = len(theta_map)
    p0 = theta_map + 0.05 * rng.standard_normal((nwalk, ndim))
    sampler = emcee.EnsembleSampler(
        nwalk, ndim, lambda t: lik.loglike(t) + float(prior.logpdf(t)[0]))
    sampler.run_mcmc(p0, nstep + nburn, progress=False)
    return sampler.get_chain(discard=nburn, flat=True), sampler


# --------------------------------------------------------------------------- #
def main():
    rng = np.random.default_rng(SEED)
    d = S.Data.weidner2013()
    grid = S.CloudGrid()
    hi = np.where(d.m_ecl > 1e3)[0]
    delta_obs = float(np.median(grid.cond_cdf(d.logM[hi], d.logm[hi])))

    bf_rows, post_rows = [], []
    chains = {"delta_obs": delta_obs}

    for model in ("M1", "M2"):
        for tau in TAUS:
            t0 = time.time()
            lik = S.SelectionLikelihood(d, grid, model=model)
            prior = S.Prior(model=model, tau=tau)
            lnz0 = lik.loglike(np.zeros(len(lik.coeffs)))

            theta_map, lp_map = map_estimate(lik, prior, rng)
            lnz_lap, H = laplace_evidence(lik, prior, theta_map, lp_map)

            chain, sampler = run_emcee(lik, prior, theta_map, rng)
            lnz_is, ess = is_evidence(lik, prior, chain, rng)
            nq = 41 if len(lik.coeffs) <= 2 else 21
            lnz_q = quadrature_evidence(lik, prior, model, tau, False, n=nq)
            lnz_qp = quadrature_evidence(lik, prior, model, tau, True, n=nq)

            acc = float(np.mean(sampler.acceptance_fraction))
            det = np.array([S.delta_predictive(lik, a, subset=hi,
                                               u_grid=U_GRID)[0]
                            for a in chain[::20]])
            marg = S.slope_margin(lik, chain)
            phys = S.physical_mask(chain, model)
            am_i = lik.coeffs.index("am")

            for name, val in zip(lik.coeffs, chain.T):
                q = np.percentile(val, [16, 50, 84])
                post_rows.append(dict(
                    model=model, tau=tau, coef=name,
                    q16=round(q[0], 3), q50=round(q[1], 3), q84=round(q[2], 3),
                    frac_negative=round(float(np.mean(val < 0)), 4),
                ))

            row = dict(
                model=model, tau=tau, npar=len(lik.coeffs),
                lnz_m0=round(lnz0, 3),
                lnz_laplace=round(lnz_lap, 3), lnz_is=round(lnz_is, 3),
                ess=round(ess, 0),
                lnz_quad=round(lnz_q, 3), lnz_quad_physical=round(lnz_qp, 3),
                bf_vs_m0=round(float(np.exp(lnz_q - lnz0)), 4),
                bf_physical=round(float(np.exp(lnz_qp - lnz0)), 4),
                acceptance=round(acc, 3),
                am_q16=round(float(np.percentile(chain[:, am_i], 16)), 3),
                am_q50=round(float(np.percentile(chain[:, am_i], 50)), 3),
                am_q84=round(float(np.percentile(chain[:, am_i], 84)), 3),
                prob_am_positive=round(float(np.mean(chain[:, am_i] > 0)), 5),
                delta_post_q16=round(float(np.percentile(det, 16)), 3),
                delta_post_q50=round(float(np.percentile(det, 50)), 3),
                delta_post_q84=round(float(np.percentile(det, 84)), 3),
                frac_post_delta_below_obs=round(float(np.mean(det <= delta_obs)), 3),
                frac_post_phys=round(float(phys.mean()), 4),
                frac_post_inverted_slope=round(float(np.mean(marg < 0)), 3),
                seconds=round(time.time() - t0, 1))
            bf_rows.append(row)
            chains[f"{model}_tau{tau}"] = chain[::10]
            print(f"{model} tau={tau}: lnZ(sym)={lnz_q:.2f} "
                  f"[lap {lnz_lap:.2f}, is {lnz_is:.2f}, ESS {ess:.0f}]  "
                  f"lnZ(phys)={lnz_qp:.2f}  "
                  f"BF={row['bf_vs_m0']:.3g}  BF_phys={row['bf_physical']:.3g}")
            print(f"           am={row['am_q50']:+.2f} "
                  f"[{row['am_q16']:+.2f},{row['am_q84']:+.2f}]  "
                  f"P(am>0)={row['prob_am_positive']:.1e}  "
                  f"Delta_post={row['delta_post_q50']:.2f} "
                  f"[{row['delta_post_q16']:.2f},{row['delta_post_q84']:.2f}]  "
                  f"{row['seconds']:.0f}s")

    with open(pit_core.GATE3 / "selection_bf.csv", "w", newline="") as f:
        wr = csv.DictWriter(f, fieldnames=list(bf_rows[0]))
        wr.writeheader()
        wr.writerows(bf_rows)
    with open(pit_core.GATE3 / "selection_posterior.csv", "w", newline="") as f:
        wr = csv.DictWriter(f, fieldnames=list(post_rows[0]))
        wr.writeheader()
        wr.writerows(post_rows)
    np.savez_compressed(pit_core.GATE3 / "selection_chain.npz", **chains)
    print(f"\nwrote {pit_core.GATE3/'selection_bf.csv'}")


if __name__ == "__main__":
    main()
