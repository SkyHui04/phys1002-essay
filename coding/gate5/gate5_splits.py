#!/usr/bin/env python3
"""
Step 8: splits, the second evidence route, and the M&C robustness fit.

Sub-commands (each writes its own file, so they can run in parallel):

    subset <name>   fit H0/H1/H2 on one mass subset -> results/gate5/splits_<name>.csv
    loo             LOO-MAP elpd for H0 and H2 on the age-cut sample
    mc              Maschberger & Clarke (2008) robustness fit (coarse grid)
    collect         merge splits_*.csv and compute within-subset Bayes factors

Subsets (all on the age<=5 Myr sample unless stated):

    all120  everything (reuses the primary fit)
    hi3     M_ecl > 1e3        the mass range the paper's claim is about
    lo3     M_ecl <= 1e3
    hi2     M_ecl > 100        where the conditional law is meaningful
    lo2     M_ecl <= 100       small-N extrapolation regime (labelled, post-hoc)
    all125  no age cut, H0 vs H0-age (the secondary age model)

The subset fits use a labelled cheaper sampler (400 live, dlogz=0.10,
24x2000) because each is a diagnostic, not a headline number; `extra="_fast"`
keeps them from colliding with the primary cache.
"""

from __future__ import annotations

import argparse
import csv
import sys
import time
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import _paths  # noqa: F401,E402

import engine as E  # noqa: E402
import models as M  # noqa: E402
import gate5_fit as F  # noqa: E402

FAST = dict(nlive=400, dlogz=0.10, nstep=2000, nburn=800, nwalk=24)
FAST_EXTRA = "_fast"

SUBSETS = {
    "all120": ("w13", None, ("H0", "H1", "H2", "H0age")),
    "hi3": ("w13", lambda s: s.mecl > 1e3, ("H0", "H1", "H2")),
    "lo3": ("w13", lambda s: s.mecl <= 1e3, ("H0", "H1", "H2")),
    "hi2": ("w13", lambda s: s.mecl > 1e2, ("H0", "H1", "H2")),
    "lo2": ("w13", lambda s: s.mecl <= 1e2, ("H0", "H1", "H2")),
    "all125": ("w13_nocut", None, ("H0", "H0age")),
}


def w13(age_cut=True):
    full = E.load_w13()
    mask = (full.age <= 5.0) if age_cut else np.ones(len(full), bool)
    return full, mask


def run_subset(name):
    kind, sel, model_names = SUBSETS[name]
    t0 = time.time()
    full, base = w13(age_cut=(kind == "w13"))
    mask = base if sel is None else (base & sel(full))
    sample = full.subset(mask)
    grid = E.NodeGrid(full).subset(mask)
    print(f"[{name}] {len(sample)} clusters, "
          f"{int((sample.mecl > 1e3).sum())} above 1e3")
    rows = []
    rng = np.random.default_rng(F.SEED)
    for mname in model_names:
        extra = "" if name == "all120" else FAST_EXTRA
        kw = {} if name == "all120" else dict(FAST)
        row, _, _ = F.fit_cached(mname, sample, grid, rng, extra=extra, **kw)
        row = dict(row, subset=name, n=int(len(sample)))
        rows.append(row)
    lnz0 = next(r["lnz_nested"] for r in rows if r["model"] == "H0")
    for r in rows:
        r["dlnz_vs_H0"] = round(float(r["lnz_nested"] - lnz0), 3)
        r["bf_vs_H0"] = round(float(np.exp(r["lnz_nested"] - lnz0)), 4)
    path = E.OUT / f"splits_{name}.csv"
    fields = []
    for r in rows:
        for k in r:
            if k not in fields:
                fields.append(k)
    with open(path, "w", newline="") as f:
        wr = csv.DictWriter(f, fieldnames=fields, restval="")
        wr.writeheader()
        wr.writerows(rows)
    for r in rows:
        print(f"  {r['model']:6s} lnZ={r['lnz_nested']:8.3f}+-{r['lnz_err']:.2f} "
              f"BF={r['bf_vs_H0']:9.4g} Delta={r['delta_pp_q50']:.3f}"
              f"[{r['delta_pp_q16']:.3f},{r['delta_pp_q84']:.3f}]")
    print(f"  wrote {path} ({time.time()-t0:.0f}s)")


# --------------------------------------------------------------------------- #
def run_loo():
    """LOO-MAP: refit without cluster i, evaluate p(y_i | theta_hat).

    A point-estimate LOO: it answers 'does the extra parameter improve
    out-of-sample prediction of individual clusters', which is the question the
    Bayes factor cannot answer on its own. Warm-started at the full-sample MAP,
    so it is cheap and stable.
    """
    full, base = w13()
    sample = full.subset(base)
    grid = E.NodeGrid(full).subset(base)
    rng = np.random.default_rng(F.SEED)
    rows, points = [], {}
    for name in ("H0", "H1", "H2"):
        t0 = time.time()
        _, chain = F.load_fit(name, sample, grid)
        model = M.make(name, sample, grid)
        theta0, _ = F.map_estimate(model, rng, n_start=4)
        elpd, pts = 0.0, []
        n = len(sample)
        for i in range(n):
            keep = np.arange(n) != i
            m = M.make(name, sample.subset(keep), grid.subset(keep))
            best = F.map_estimate(m, np.random.default_rng(1000 + i), n_start=1,
                                  x0=theta0)
            # evaluate cluster i itself under theta_hat_{-i}: a one-cluster model
            one = np.arange(n) == i
            mi = M.make(name, sample.subset(one), grid.subset(one))
            p_i = float(np.maximum(F._pointwise(mi, best[0])[0], 1e-300))
            elpd += float(np.log(p_i))
            pts.append(float(np.log(p_i)))
        pts = np.array(pts)
        points[name] = pts
        rows.append(dict(model=name, elpd_loo=round(float(elpd), 2),
                         se=round(float(np.sqrt(len(pts) * np.var(pts))), 2),
                         worst_cluster=round(float(pts.min()), 2),
                         n=len(sample), seconds=round(time.time() - t0, 0)))
        print(f"  {name:6s} elpd_loo={elpd:9.2f} "
              f"(+/-{np.sqrt(len(pts)*np.var(pts)):.2f})  {time.time()-t0:.0f}s")
    base_model = next(r for r in rows if r["model"] == "H0")
    for r in rows:
        r["delpd_vs_H0"] = round(float(r["elpd_loo"] - base_model["elpd_loo"]), 2)
        # paired standard error: the same 120 clusters are predicted by both
        # models, so the difference is far less noisy than the two totals suggest
        d = points[r["model"]] - points["H0"]
        r["se_paired_vs_H0"] = round(float(np.sqrt(len(d) * np.var(d))), 2)
    np.savez(E.OUT / "loo_points.npz", uid=sample.uid, **points)
    path = E.OUT / "loo.csv"
    with open(path, "w", newline="") as f:
        wr = csv.DictWriter(f, fieldnames=list(rows[0]))
        wr.writeheader()
        wr.writerows(rows)
    print(f"  wrote {path}")


# --------------------------------------------------------------------------- #
def run_mc():
    """M&C 2008: 77 clusters, no per-cluster errors, no ages, max 1029 M_sun.

    One shared dispersion, so sigma_m is set to a negligible 0.02 and sigma_int
    carries the whole scatter; its prior is widened to U[0.05, 0.80] because here
    it is the *total* dispersion, not an extra term (labelled deviation).
    """
    t0 = time.time()
    s = E.load_mc()
    s.sig_m = np.full(len(s), 0.02)
    alphas = np.linspace(2.0, 2.7, 5)
    logmups = np.unique(np.round(np.concatenate([
        np.arange(0.7, 2.51, 0.15), [np.log10(150.0)]]), 6))
    grid = E.NodeGrid(s, alpha_nodes=alphas, logmup_nodes=logmups)
    print(f"[mc] {len(s)} clusters, grid {grid.D.shape}, max M_ecl={s.mecl.max():.0f}")
    rng = np.random.default_rng(F.SEED)
    rows = []
    for name in ("H0", "H2"):
        prior = M.Prior(name)
        prior.replace("sig_int", M.Prior1D("uniform", lo=0.05, hi=0.80))
        row, _, _ = F.fit_cached(name, s, grid, rng, extra="_mc_shared_scatter",
                                 prior=prior, **FAST)
        rows.append(dict(row, subset="mc", n=int(len(s))))
    lnz0 = rows[0]["lnz_nested"]
    for r in rows:
        r["dlnz_vs_H0"] = round(float(r["lnz_nested"] - lnz0), 3)
        r["bf_vs_H0"] = round(float(np.exp(r["lnz_nested"] - lnz0)), 4)
    path = E.OUT / "splits_mc.csv"
    fields = []
    for r in rows:
        for k in r:
            if k not in fields:
                fields.append(k)
    with open(path, "w", newline="") as f:
        wr = csv.DictWriter(f, fieldnames=fields, restval="")
        wr.writeheader()
        wr.writerows(rows)
    for r in rows:
        print(f"  {r['model']:6s} lnZ={r['lnz_nested']:8.3f} BF={r['bf_vs_H0']:.4g}")
    print(f"  wrote {path} ({time.time()-t0:.0f}s)")


# --------------------------------------------------------------------------- #
def collect():
    files = sorted(E.OUT.glob("splits_*.csv"))
    rows = []
    for p in files:
        with open(p) as f:
            rows.extend(list(csv.DictReader(f)))
    if not rows:
        print("no splits_*.csv files")
        return
    out = E.OUT / "splits.csv"
    fields = []
    for r in rows:
        for k in r:
            if k not in fields:
                fields.append(k)
    with open(out, "w", newline="") as f:
        wr = csv.DictWriter(f, fieldnames=fields, restval="")
        wr.writeheader()
        wr.writerows(rows)
    print(f"wrote {out} ({len(rows)} rows from {len(files)} files)")
    for r in rows:
        print(f"  {r['subset']:7s} {r['model']:6s} n={r['n']:>3s} "
              f"BF={float(r['bf_vs_H0']):9.4g} Delta={r['delta_pp_q50']}")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("command", choices=["subset", "loo", "mc", "collect"])
    ap.add_argument("name", nargs="?", default="all120")
    a = ap.parse_args()
    if a.command == "subset":
        run_subset(a.name)
    elif a.command == "loo":
        run_loo()
    elif a.command == "mc":
        run_mc()
    else:
        collect()


if __name__ == "__main__":
    main()
