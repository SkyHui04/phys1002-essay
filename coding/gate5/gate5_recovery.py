#!/usr/bin/env python3
"""
Step 10: injection-recovery.

Check MAP parameter recovery under the W13 design. The four truth settings
each use 12 replicates; every catalogue is refitted with H0 and H2.

Outputs
-------
results/gate5/recovery.csv            one row per replicate and fitted model
results/gate5/recovery_summary.csv    MAP bias and across-replicate scatter
"""

from __future__ import annotations

import csv
import sys
import time
from dataclasses import replace
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import _paths  # noqa: F401,E402

import engine as E  # noqa: E402
import models as M  # noqa: E402
import gate5_fit as F  # noqa: E402

N_REP = 12
SIG_INT_TRUE = 0.10
TRUTHS = {
    # (alpha, logMup, beta) ; beta is ignored for H0
    "H0": [(2.35, 1.90, 0.0), (2.55, 2.10, 0.0), (2.20, 1.70, 0.0)],
    "H2": [(2.30, 1.61, 0.27)],      # near the H2 posterior median
}


def simulate(grid, sample, rng, alpha, logmup, beta):
    """One synthetic catalogue with the real design."""
    logmup_i = logmup if beta == 0 else np.clip(
        logmup + beta * (sample.logM - 3.0), E.LOGMUP_NODES[0], E.LOGMUP_NODES[-1])
    # Match the likelihood's discrete mixture over bin centers and its noise.
    cdf = np.cumsum(grid.density(alpha, logmup_i), axis=1)
    uniforms = rng.random(len(sample)) * cdf[:, -1]
    y_true = E.LOGM[np.sum(cdf <= uniforms[:, None], axis=1)]
    sigma = np.hypot(sample.sig_m, SIG_INT_TRUE)
    y_obs = y_true + sigma * rng.standard_normal(len(sample))
    return replace(sample, name=sample.name + "_syn", logm=y_obs, mmax=10 ** y_obs)


def _checkpoint(rows):
    """Write after every replicate so a crash cannot destroy 20 minutes of fits."""
    path = E.OUT / "recovery.csv"
    tmp = path.with_suffix(".tmp")
    with tmp.open("w", newline="") as f:
        wr = csv.DictWriter(f, fieldnames=list(rows[0]))
        wr.writeheader()
        wr.writerows(rows)
    tmp.replace(path)


def main():
    t0 = time.time()
    full = E.load_w13()
    base = full.age <= 5.0
    sample = full.subset(base)
    grid = E.NodeGrid(full).subset(base)
    rng = np.random.default_rng(F.SEED)

    rows = []
    for truth_model, truths in TRUTHS.items():
        for ti, (alpha, logmup, beta) in enumerate(truths):
            for rep in range(N_REP):
                syn = simulate(grid, sample, rng, alpha, logmup, beta)
                syn_grid = grid.with_sample(syn)
                for cand in ("H0", "H2"):
                    model = M.make(cand, syn_grid.sample, syn_grid)
                    theta, _ = F.map_estimate(model, rng, n_start=3)
                    p = model.unpack(theta)
                    rows.append(dict(
                        truth=truth_model, truth_set=ti, rep=rep, fit=cand,
                        alpha_true=alpha, alpha_hat=round(float(p["alpha"]), 4),
                        logMup_true=logmup, logMup_hat=round(float(p["logMup"]), 4),
                        beta_true=beta, beta_hat=round(float(p.get("beta", 0.0)), 4),
                        sig_int_true=SIG_INT_TRUE, sig_int_hat=round(float(p["sig_int"]), 4),
                    ))
                _checkpoint(rows)
    print(f"{len(rows)} refits in {time.time()-t0:.0f}s")

    out = E.OUT
    summary = []
    for truth_model, truths in TRUTHS.items():
        for ti, (alpha, logmup, beta) in enumerate(truths):
            for cand in ("H0", "H2"):
                sub = [r for r in rows if r["truth"] == truth_model
                       and r["truth_set"] == ti and r["fit"] == cand]
                params = [("alpha", alpha), ("logMup", logmup),
                          ("sig_int", SIG_INT_TRUE)]
                if cand != "H0":
                    params.append(("beta", beta))
                for par, true in params:
                    v = np.array([r[f"{par}_hat"] for r in sub], float)
                    summary.append(dict(
                        truth=truth_model, truth_set=ti, fit=cand, param=par,
                        truth_value=true, mean_hat=round(float(v.mean()), 4),
                        bias=round(float(v.mean() - true), 4),
                        sd=round(float(v.std(ddof=1)), 4)))
    with open(out / "recovery_summary.csv", "w", newline="") as f:
        wr = csv.DictWriter(f, fieldnames=list(summary[0]))
        wr.writeheader()
        wr.writerows(summary)
    for r in summary:
        print(f"  {r['truth']} set{r['truth_set']} {r['fit']:4s} {r['param']:8s} "
              f"bias={r['bias']!s:>8s} sd={r['sd']!s:>7s}")
    print(f"\nwrote {out/'recovery.csv'}, {out/'recovery_summary.csv'} "
          f"({time.time()-t0:.0f}s)")


if __name__ == "__main__":
    main()
