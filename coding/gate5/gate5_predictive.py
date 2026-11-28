#!/usr/bin/env python3
"""
Step 7: posterior-predictive and prior-predictive checks.

Two questions, deliberately separated.

1. **Posterior predictive.** With the parameters fixed at each model's posterior,
   where does the observed PIT sit? Delta_pp is the same statistic the paper
   already reports (median u above 1e3 Msun), so this is the bridge to Gates 2-4.
   The PIT includes the measurement scatter and sigma_int, otherwise H1's PIT is
   a 0/1 step function and cannot be compared.

2. **Prior predictive.** If (alpha, M_up) were drawn from the H0 prior and m_max
   generated under random sampling, what is the distribution of Delta evaluated at
   the canonical (2.35, 150)? This asks whether the observed 0.086 is surprising
   *given prior uncertainty in the IMF*, rather than given one fixed IMF.

Outputs
-------
results/gate5/predictive.csv
results/gate5/prior_predictive.csv
results/gate5/pit_age5.npz
"""

from __future__ import annotations

import csv
import sys
from pathlib import Path

import numpy as np
from scipy import stats

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import _paths  # noqa: F401,E402

import engine as E  # noqa: E402
import models as M  # noqa: E402
import gate5_fit as F  # noqa: E402

BINS = ((0.85, 1.50), (1.50, 2.00), (2.00, 2.50),
        (2.50, 3.00), (3.00, 3.50), (3.50, 6.00))
N_PRIOR_DRAWS = 300


def load():
    full = E.load_w13()
    mask = full.age <= 5.0
    return full, mask, full.subset(mask), E.NodeGrid(full).subset(mask)


def posterior_predictive(full, mask, sample, grid):
    rows, pits = [], {}
    hi = sample.mecl > 1e3
    for name in F.MODELS:
        _, chain = F.load_fit(name, sample, grid)
        model = M.make(name, sample, grid)
        draws = chain[::max(1, len(chain) // F.N_PIT_DRAWS)]
        u = np.array([model.u(t) for t in draws])
        pits[name] = u
        delta = np.median(u[:, hi], axis=1)
        ks = np.array([stats.kstest(r, "uniform").pvalue for r in u])
        row = dict(
            model=name, n=len(sample), ndraw=len(draws),
            delta_q16=round(float(np.percentile(delta, 16)), 3),
            delta_q50=round(float(np.percentile(delta, 50)), 3),
            delta_q84=round(float(np.percentile(delta, 84)), 3),
            ks_p_med=round(float(np.median(ks)), 4),
            ks_frac_p_lt_005=round(float(np.mean(ks < 0.05)), 3),
            u_med_all=round(float(np.median(np.median(u, axis=1))), 3),
        )
        for lo, up in BINS:
            sel = (sample.logM >= lo) & (sample.logM < up)
            tag = f"{lo:g}-{up:g}"
            row[f"n_{tag}"] = int(sel.sum())
            row[f"u_{tag}"] = (round(float(np.median(np.median(u[:, sel], axis=1))), 3)
                               if sel.any() else "")
        rows.append(row)
        print(f"  {name:6s} Delta={row['delta_q50']:.3f}"
              f"[{row['delta_q16']:.3f},{row['delta_q84']:.3f}]  "
              f"KS p med={row['ks_p_med']:.3f}  "
              f"frac p<0.05={row['ks_frac_p_lt_005']:.2f}")
    return rows, pits


def prior_predictive(full, mask, grid):
    """Delta at the canonical IMF when (alpha, M_up) come from the H0 prior."""
    g_bw = E.NodeGrid(full, alpha_nodes=[2.35],
                      logmup_nodes=[np.log10(150.0)],
                      sig_M_override=E.PUBLISHED_BW).subset(mask)
    rng = np.random.default_rng(20261125)
    alphas = M.ALPHA.sample(rng, N_PRIOR_DRAWS)
    logmups = M.LOGMUP.sample(rng, N_PRIOR_DRAWS)
    hi = g_bw.sample.mecl > 1e3
    observed_delta = float(np.median(g_bw.cdf(2.35, np.log10(150.0))[hi]))
    deltas, kss = [], []
    for a, u in zip(alphas, logmups):
        # generate at (alpha, M_up) from the full grid, evaluate at the canonical
        # IMF: sampling and evaluating with the same single-node grid would be
        # uniform by construction and would test nothing
        logm = grid.sample_mmax(a, u, rng)
        pit = g_bw.cdf(2.35, np.log10(150.0), logm=logm)
        deltas.append(float(np.median(pit[hi])))
        kss.append(float(stats.kstest(pit, "uniform").pvalue))
    deltas = np.array(deltas)
    rows = [
        dict(quantity="n_prior_draws", value=N_PRIOR_DRAWS,
             note="alpha ~ N(2.35,0.15) on [2,2.7]; logMup ~ U[1.3,2.5]"),
        dict(quantity="delta_median", value=round(float(np.median(deltas)), 4),
             note="Delta of synthetic catalogues evaluated at (2.35,150)"),
        dict(quantity="delta_q05", value=round(float(np.percentile(deltas, 5)), 4),
             note=""),
        dict(quantity="delta_q95", value=round(float(np.percentile(deltas, 95)), 4),
             note=""),
        dict(quantity="delta_q16", value=round(float(np.percentile(deltas, 16)), 4),
             note=""),
        dict(quantity="delta_q84", value=round(float(np.percentile(deltas, 84)), 4),
             note=""),
         dict(quantity="observed_delta", value=round(observed_delta, 4),
              note="same age-cut clusters as simulations, global 0.249 kernel"),
        dict(quantity="observed_percentile",
              value=round(float(np.mean(deltas <= observed_delta)) * 100, 1),
             note="percentile of the observed Delta in the prior predictive"),
        dict(quantity="frac_ks_p_lt_005",
             value=round(float(np.mean(np.array(kss) < 0.05)), 3),
             note="fraction of prior-predictive catalogues that would 'reject' H0"),
    ]
    print(f"  prior-predictive Delta: median {np.median(deltas):.3f} "
          f"[{np.percentile(deltas, 5):.3f}, {np.percentile(deltas, 95):.3f}]; "
           f"observed {observed_delta:.4f} at percentile "
           f"{np.mean(deltas <= observed_delta) * 100:.1f}")
    return rows, deltas


def main():
    full, mask, sample, grid = load()
    print(f"sample: {len(sample)} clusters, age <= 5 Myr")

    print("\nposterior predictive (PIT includes measurement + sigma_int)")
    rows, pits = posterior_predictive(full, mask, sample, grid)

    print("\nprior predictive at the canonical IMF")
    pp_rows, deltas = prior_predictive(full, mask, grid)

    out = E.OUT
    fields = []
    for r in rows:
        for k in r:
            if k not in fields:
                fields.append(k)
    with open(out / "predictive.csv", "w", newline="") as f:
        wr = csv.DictWriter(f, fieldnames=fields, restval="")
        wr.writeheader()
        wr.writerows(rows)
    with open(out / "prior_predictive.csv", "w", newline="") as f:
        wr = csv.DictWriter(f, fieldnames=["quantity", "value", "note"], restval="")
        wr.writeheader()
        wr.writerows(pp_rows)
    np.savez_compressed(
        out / "pit_age5.npz",
        logM=sample.logM, logm=sample.logm, mecl=sample.mecl, mmax=sample.mmax,
        age=sample.age, prior_delta=deltas,
        **{f"u_{k}": v for k, v in pits.items()})
    print(f"\nwrote {out/'predictive.csv'}, {out/'prior_predictive.csv'}, "
          f"{out/'pit_age5.npz'}")


if __name__ == "__main__":
    main()
