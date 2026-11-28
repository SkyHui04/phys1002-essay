#!/usr/bin/env python3
"""
Gate 5, step 6: MAP, posterior, evidence and Bayes factors for H0/H1/H2/H0-age.

Three evidence routes, because the Bayes factor is the paper's most fragile
number and the plan pre-registers a cross-check:

  lnZ_nested   dynesty static nested sampling (primary)
  lnZ_laplace  Gaussian approximation at the MAP (cheap, biased low)
  lnZ_is       importance sampling from a Gaussian fitted to the chain

and a second, prior-insensitive route in `gate5_splits.py` (WAIC + exact LOO).

Outputs
-------
results/gate5/evidence.csv
results/gate5/posterior.csv
results/gate5/chains_<model>.npz
"""

from __future__ import annotations

import csv
import sys
import time
from pathlib import Path

import numpy as np
from scipy.optimize import minimize

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import _paths  # noqa: F401,E402

import emcee  # noqa: E402
from dynesty import NestedSampler  # noqa: E402

import engine as E  # noqa: E402
import models as M  # noqa: E402

SEED = 20261125
N_WALK, N_STEP, N_BURN = 32, 3000, 1000
N_LIVE = 500
DLOGZ = 0.05
MODELS = ("H0", "H1", "H2", "H0age")
N_PIT_DRAWS = 1000


# --------------------------------------------------------------------------- #
def neg_logpost(theta, model):
    lp = float(model.prior.logpdf(theta)[0])
    if not np.isfinite(lp):
        return 1e30
    ll = model.loglike(theta)
    if not np.isfinite(ll):
        return 1e30
    return -(ll + lp)


def map_estimate(model, rng, n_start=8, x0=None):
    best = None
    lo = np.array([b[0] for b in model.prior.bounds()])
    hi = np.array([b[1] for b in model.prior.bounds()])
    starts = ([np.asarray(x0, float)] if x0 is not None else []) + \
             [model.prior.sample(rng, 1)[0] for _ in range(n_start)]
    for x0 in starts:
        r = minimize(neg_logpost, x0, args=(model,), method="Nelder-Mead",
                     options=dict(maxiter=6000, xatol=1e-7, fatol=1e-9))
        x = np.clip(r.x, lo + 1e-9, hi - 1e-9)
        f = -neg_logpost(x, model)
        if best is None or f > best[1]:
            best = (x, f)
    return best


def laplace_evidence(model, theta_map, logpost_map, h=1e-4):
    d = len(theta_map)
    H = np.zeros((d, d))
    for i in range(d):
        for j in range(i, d):
            ei, ej = np.zeros(d), np.zeros(d)
            ei[i] = ej[j] = h
            fpp = -neg_logpost(theta_map + ei + ej, model)
            fpm = -neg_logpost(theta_map + ei - ej, model)
            fmp = -neg_logpost(theta_map - ei + ej, model)
            fmm = -neg_logpost(theta_map - ei - ej, model)
            H[i, j] = H[j, i] = (fpp - fpm - fmp + fmm) / (4 * h * h)
    sign, logdet = np.linalg.slogdet(-H)
    if sign <= 0:
        return np.nan
    return float(logpost_map + 0.5 * d * np.log(2 * np.pi) - 0.5 * logdet)


def is_evidence(model, chain, rng, n=40_000):
    mu = chain.mean(axis=0)
    cov = np.cov(chain.T)
    cov = np.atleast_2d(cov) + np.eye(len(mu)) * 1e-10
    L = np.linalg.cholesky(cov)
    z = rng.standard_normal((n, len(mu)))
    x = mu + z @ L.T
    logq = (-0.5 * np.sum(z ** 2, axis=1) - np.sum(np.log(np.diag(L)))
            - 0.5 * len(mu) * np.log(2 * np.pi))
    logf = np.array([model.logpost(t) for t in x])
    lw = logf - logq
    mx = lw.max()
    w = np.exp(lw - mx)
    return float(mx + np.log(w.mean())), float(w.sum() ** 2 / np.sum(w ** 2))


def run_emcee(model, theta_map, rng, nstep=N_STEP, nburn=N_BURN, nwalk=N_WALK):
    lo = np.array([b[0] for b in model.prior.bounds()])
    hi = np.array([b[1] for b in model.prior.bounds()])
    scale = 0.02 * (hi - lo)
    p0 = theta_map + scale * rng.standard_normal((nwalk, model.ndim))
    p0 = np.clip(p0, lo + 1e-9, hi - 1e-9)
    sampler = emcee.EnsembleSampler(nwalk, model.ndim, model.logpost)
    sampler.run_mcmc(p0, nstep + nburn, progress=False)
    return sampler.get_chain(discard=nburn, flat=True), sampler


def waic(model, chain):
    """WAIC from the posterior chain (pointwise log likelihood)."""
    keep = chain[::max(1, len(chain) // 1000)]
    return summarize_waic(pointwise_loglike(model, keep))


def pointwise_loglike(model, draws):
    return np.array([np.log(np.maximum(_pointwise(model, th), 1e-300))
                     for th in draws])


def summarize_waic(loglike):
    lppd = np.logaddexp.reduce(loglike, axis=0) - np.log(len(loglike))
    p_waic = loglike.var(axis=0).sum()
    l_waic = lppd.sum() - p_waic
    return float(-2 * l_waic), float(p_waic)


def prior_sensitivity(chains, rows):
    """Reweight nominal posteriors to estimate evidence under alternate priors."""
    from scipy.special import logsumexp

    evidence = {row["model"]: row["lnz_nested"] for row in rows}
    diagnostics = []
    for param, spec, widths in (("sig_int", M.SIGINT, (0.10, 0.30)),
                                ("alpha", M.ALPHA, (0.10, 0.25))):
        for width in widths:
            alternate = M.Prior1D(spec.kind, spec.loc, width, spec.lo, spec.hi)
            baseline = None
            for name in MODELS:
                chain = chains[name]
                values = chain[:, M.Prior(name).names.index(param)]
                logw = alternate._tn().logpdf(values) - spec._tn().logpdf(values)
                lnz = evidence[name] + logsumexp(logw) - np.log(len(logw))
                if name == "H0":
                    baseline = lnz
                diagnostics.append(dict(parameter=param, width=width, model=name,
                                        lnz=round(float(lnz), 3),
                                        bf_vs_H0=round(float(np.exp(lnz - baseline)), 4),
                                        weight_ess_fraction=round(float(np.exp(
                                            2 * logsumexp(logw) - logsumexp(2 * logw)
                                        ) / len(logw)), 3)))
    return diagnostics


def _pointwise(model, theta):
    """Per-cluster predictive density, used by WAIC/LOO."""
    if isinstance(model, M.H1):
        p = model.unpack(theta)
        return E.h1_loglike(model.sample, p["alpha"], 10 ** p["logMup"],
                            p["sig_int"])[1]
    if isinstance(model, M.H2):
        p = model.unpack(theta)
        return model.grid.loglike(p["alpha"], model._logmup(theta),
                                  p["sig_int"])[1]
    if isinstance(model, M.H0Age):
        p = model.unpack(theta)
        return model.grid.loglike(p["alpha"], p["logMup"], p["sig_int"],
                                  shift=model.age_shift(theta))[1]
    p = model.unpack(theta)
    return model.grid.loglike(p["alpha"], p["logMup"], p["sig_int"])[1]


def pit_summary(model, chain):
    from scipy import stats

    draws = chain[::max(1, len(chain) // N_PIT_DRAWS)]
    u = np.array([model.u(t) for t in draws])
    hi = model.sample.mecl > 1e3
    delta = np.median(u[:, hi], axis=1) if hi.any() else np.full(len(u), np.nan)
    quantiles = np.percentile(delta, [16, 50, 84])
    ks = [stats.kstest(row, "uniform").pvalue for row in u]
    return dict(zip(("delta_pp_q16", "delta_pp_q50", "delta_pp_q84", "ks_p_med"),
                    np.round([*quantiles, np.median(ks)], 3)))


# --------------------------------------------------------------------------- #
def fit_model(name, sample, grid, rng, verbose=True, nlive=N_LIVE,
              nstep=N_STEP, nburn=N_BURN, dlogz=DLOGZ, nwalk=N_WALK, prior=None):
    t0 = time.time()
    model = M.make(name, sample, grid)
    if prior is not None:
        model.prior = prior
    theta_map, logpost_map = map_estimate(model, rng)
    lnz_lap = laplace_evidence(model, theta_map, logpost_map)
    lnL_map = model.loglike(theta_map)

    # ---- nested sampling -------------------------------------------------- #
    def loglike_ns(theta):
        ll = model.loglike(theta)
        return ll if np.isfinite(ll) else -1e300

    ns = NestedSampler(loglike_ns, model.prior.transform, model.ndim,
                       nlive=nlive, bound="multi", sample="auto",
                       rstate=np.random.default_rng(SEED + 1))
    ns.run_nested(dlogz=dlogz, print_progress=False)
    res = ns.results
    lnz_ns, lnz_err = float(res.logz[-1]), float(res.logzerr[-1])

    # ---- posterior -------------------------------------------------------- #
    chain, sampler = run_emcee(model, theta_map, rng, nstep=nstep, nburn=nburn,
                                nwalk=nwalk)
    lnz_is, ess = is_evidence(model, chain, rng)
    waic_val, p_waic = waic(model, chain)

    acc = float(np.mean(sampler.acceptance_fraction))
    try:
        tau = float(np.max(sampler.get_autocorr_time(quiet=True)))
    except Exception:
        tau = np.nan

    post = []
    for k, pname in enumerate(model.names):
        q = np.percentile(chain[:, k], [16, 50, 84])
        post.append(dict(model=name, param=pname, q16=round(q[0], 4),
                         q50=round(q[1], 4), q84=round(q[2], 4),
                         mean=round(float(chain[:, k].mean()), 4),
                         sd=round(float(chain[:, k].std()), 4)))

    clip = np.array([model.clip_fraction(t) for t in chain[::20]])

    row = dict(
        model=name, n=len(sample), npar=model.ndim,
        lnz_nested=round(lnz_ns, 3), lnz_err=round(lnz_err, 3),
        lnz_laplace=round(lnz_lap, 3), lnz_is=round(lnz_is, 3), ess_is=round(ess, 0),
        waic=round(waic_val, 2), p_waic=round(p_waic, 2),
        lnL_map=round(lnL_map, 2), logpost_map=round(logpost_map, 2),
        clip_frac=round(float(clip.mean()), 3),
        clip_frac_max=round(float(clip.max()), 3),
        acceptance=round(acc, 3), tau=round(tau, 1),
        seconds=round(time.time() - t0, 1),
    )
    row.update(pit_summary(model, chain))
    for k, pname in enumerate(model.names):
        row[f"map_{pname}"] = round(float(theta_map[k]), 4)
    if verbose:
        print(f"{name:6s} lnZ={lnz_ns:8.3f}+-{lnz_err:.2f}  lap={lnz_lap:8.3f}  "
              f"is={lnz_is:8.3f}  WAIC={waic_val:8.2f}  "
              f"Delta={row['delta_pp_q50']:.3f}"
              f"[{row['delta_pp_q16']:.3f},{row['delta_pp_q84']:.3f}]  "
              f"acc={acc:.2f}  {row['seconds']:.0f}s")
    return row, post, chain


# --------------------------------------------------------------------------- #
def cache_tag(sample):
    """Short identifier for a sample, so fits are resumable and never mixed."""
    import hashlib
    h = hashlib.sha1(np.round(np.c_[sample.logM, sample.logm], 8).tobytes()).hexdigest()[:8]
    return f"n{len(sample)}_{h}"


def fit_tag(sample, grid):
    """Identity of a fit: sample + node grid (both change the evidence)."""
    gtag = (f"g{len(grid.alpha_nodes)}x{len(grid.logmup_nodes)}"
            f"u{grid.logmup_nodes[0]:.2f}")
    return f"{cache_tag(sample)}_{gtag}"


def load_fit(name, sample, grid, extra=""):
    import json
    path = E.OUT / f"fit_{fit_tag(sample, grid) + extra}_{name}.npz"
    if not path.exists():
        raise FileNotFoundError(f"no fit at {path}; run the fitting step first")
    d = np.load(path)
    return json.loads(str(d["row"])), d["chain"]


def fit_cached(name, sample, grid, rng, verbose=True, extra="", **kw):
    """Fit, or load a previous fit of the same model on the same sample+grid."""
    import json
    # the grid is part of the identity: a refit on a different node grid must not
    # silently reuse the old evidence (amendment A4)
    tag = fit_tag(sample, grid) + extra
    path = E.OUT / f"fit_{tag}_{name}.npz"
    if path.exists():
        d = np.load(path)
        row = json.loads(str(d["row"]))
        chain = d["chain"]
        if not bool(row.get("waic_log_mean", False)):
            waic_val, p_waic = waic(M.make(name, sample, grid), chain)
            row.update(waic=round(waic_val, 2), p_waic=round(p_waic, 2))
        if not bool(row.get("pit_observed", False)):
            row.update(pit_summary(M.make(name, sample, grid), chain))
        if verbose:
            print(f"{name:6s} (cached) lnZ={row['lnz_nested']:8.3f}  "
                  f"Delta={row['delta_pp_q50']:.3f}")
        return row, [dict(zip(("model", "param", "q16", "q50", "q84", "mean", "sd"),
                               r)) for r in json.loads(str(d["post"]))], chain

    row, post, chain = fit_model(name, sample, grid, rng, verbose=verbose, **kw)
    row["waic_log_mean"] = True
    row["pit_observed"] = True
    np.savez_compressed(path, chain=chain, row=json.dumps(row),
                        post=json.dumps([[p["model"], p["param"], p["q16"], p["q50"],
                                          p["q84"], p["mean"], p["sd"]] for p in post]))
    return row, post, chain


def main():
    rng = np.random.default_rng(SEED)
    full = E.load_w13()
    mask = full.age <= 5.0
    sample = full.subset(mask)
    grid = E.NodeGrid(full).subset(mask)
    assert len(grid.sample) == len(sample)
    assert np.allclose(grid.sample.logm, sample.logm)
    print(f"sample: {len(sample)} clusters, age <= 5 Myr")

    rows, posts, chains, pointwise = [], [], {}, {}
    for name in MODELS:
        row, post, chain = fit_cached(name, sample, grid, rng)
        rows.append(row)
        posts.extend(post)
        chains[name] = chain
        draws = chain[::max(1, len(chain) // 1000)]
        pointwise[name] = pointwise_loglike(M.make(name, sample, grid), draws)
        waic_val, p_waic = summarize_waic(pointwise[name])
        row.update(waic=round(waic_val, 2), p_waic=round(p_waic, 2))

    lnz0 = next(r["lnz_nested"] for r in rows if r["model"] == "H0")
    for r in rows:
        r["bf_vs_H0"] = round(float(np.exp(r["lnz_nested"] - lnz0)), 4)
        r["dlnz_vs_H0"] = round(float(r["lnz_nested"] - lnz0), 3)

    fields = []
    for r in rows:
        for k in r:
            if k not in fields:
                fields.append(k)
    out = E.OUT
    with open(out / "evidence.csv", "w", newline="") as f:
        wr = csv.DictWriter(f, fieldnames=fields, restval="")
        wr.writeheader()
        wr.writerows(rows)
    with open(out / "posterior.csv", "w", newline="") as f:
        wr = csv.DictWriter(f, fieldnames=list(posts[0]))
        wr.writeheader()
        wr.writerows(posts)
    sensitivity = prior_sensitivity(chains, rows)
    with open(out / "prior_sensitivity.csv", "w", newline="") as f:
        wr = csv.DictWriter(f, fieldnames=list(sensitivity[0]))
        wr.writeheader()
        wr.writerows(sensitivity)
    np.savez_compressed(out / "chains_age5.npz", **chains)
    np.savez_compressed(out / "pointwise_age5.npz", uid=sample.uid, logM=sample.logM,
                        logm=sample.logm, age=sample.age, **pointwise)
    print(f"\nwrote {out/'evidence.csv'}")


if __name__ == "__main__":
    main()
