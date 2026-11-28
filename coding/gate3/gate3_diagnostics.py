#!/usr/bin/env python3
"""
Gate 3, step 5: does the deficit behave like a selection effect?

If the high-mass deficit is caused by cluster-inclusion selection, the deficit
must track the variables that drive selection: it should steepen with distance
(the flux limit) and with age (O stars die), and it should be absent where
selection is weak. This script tests that independently of any fit.

u_i = F(m_max,i | M_ecl,i) is the PIT value from the accepted test. Under H0,
u is uniform and independent of every covariate. Under a selection explanation
it must correlate with the selection variables *at fixed M_ecl*.

Reported: raw and partial Spearman correlations with bootstrap CIs, binned
medians, and the Maschberger & Clarke cross-check.

Outputs
-------
results/gate3/selection_trends.csv
"""

from __future__ import annotations

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import _paths  # noqa: F401,E402  (puts coding/core on sys.path)

import csv

import numpy as np
from scipy import stats

import pit_core
import selection as S


def ranked(x):
    return stats.rankdata(x)


def partial_spearman(x, y, controls):
    """Spearman correlation of x, y after removing the controls (rank space)."""
    rx, ry = ranked(x), ranked(y)
    C = np.column_stack([ranked(c) for c in controls] + [np.ones(len(x))])
    rx = rx - C @ np.linalg.lstsq(C, rx, rcond=None)[0]
    ry = ry - C @ np.linalg.lstsq(C, ry, rcond=None)[0]
    return float(np.corrcoef(rx, ry)[0, 1])


def bootstrap_partial(x, y, controls, n=2000, seed=1):
    rng = np.random.default_rng(seed)
    out = np.empty(n)
    for k in range(n):
        i = rng.integers(0, len(x), len(x))
        out[k] = partial_spearman(x[i], y[i], [c[i] for c in controls])
    return np.percentile(out, [2.5, 97.5])


def main():
    d = S.Data.weidner2013()
    grid = S.CloudGrid()
    u = grid.cond_cdf(d.logM, d.logm)
    has_d = np.isfinite(d.distance)
    hi = d.m_ecl > 1e3

    print(f"n = {len(u)}; distance available for {has_d.sum()}; "
          f"high-mass n = {hi.sum()}\n")

    # ---- partial correlations ------------------------------------------ #
    # control set: the other selection covariates, always including log M_ecl
    rows = []
    specs = {
        "log M_ecl": d.logM,
        "log age": np.log10(d.age),
        "log distance": np.log10(np.where(has_d, d.distance, 1.0)),
    }
    for name, x in specs.items():
        mask = has_d if name == "log distance" else np.ones(len(u), bool)
        others = [v for k, v in specs.items() if k != name]
        controls = [c[mask] for c in others]
        rho = partial_spearman(x[mask], u[mask], controls)
        lo, hiq = bootstrap_partial(x[mask], u[mask], controls)
        raw = stats.spearmanr(x[mask], u[mask])
        rows.append(dict(quantity=name, subset="all", n=int(mask.sum()),
                         rho_raw=round(float(raw.statistic), 3),
                         p_raw=float(f"{raw.pvalue:.2e}"),
                         rho_partial=round(rho, 3),
                         ci_lo=round(float(lo), 3), ci_hi=round(float(hiq), 3),
                         excludes_zero=bool(lo * hiq > 0)))
        print(f"  u vs {name:13s} rho_raw={raw.statistic:+.3f} "
              f"(p={raw.pvalue:.1e})  rho_partial={rho:+.3f} "
              f"[{lo:+.3f},{hiq:+.3f}]")

    # ---- does the deficit steepen with distance / age? ------------------ #
    # tertiles are computed *within* the high-mass sample: that is the sample
    # whose u values carry the deficit.
    for name, x in (("distance", d.distance), ("age", d.age)):
        ok = np.isfinite(x) & hi
        q = np.quantile(x[ok], [1 / 3, 2 / 3])
        groups = np.digitize(x, q)
        line = f"\n  median u by {name} tertile (high-mass only):"
        for g in range(3):
            m = ok & (groups == g)
            line += (f"  T{g+1} (n={int(m.sum())}) = {np.median(u[m]):.3f}")
            rows.append(dict(quantity=f"median u, {name} tertile {g+1}",
                             subset="M_ecl>1e3", n=int(m.sum()),
                             rho_raw="", p_raw="", rho_partial="",
                             ci_lo="", ci_hi="",
                             excludes_zero="", value=round(float(np.median(u[m])), 3)))
        print(line)

    # ---- Maschberger & Clarke cross-check ------------------------------- #
    rows_mc, c = pit_core.load_columns("MaschbergerClarke2008")
    u_mc = grid.cond_cdf(np.log10(c["m_ecl"]), np.log10(c["m_max"]))
    k = stats.kstest(u_mc, "uniform")
    print(f"\n  M&C 2008: n={len(u_mc)} (max M_ecl={c['m_ecl'].max():.0f}), "
          f"median u={np.median(u_mc):.3f}, KS p={k.pvalue:.2e}")
    rows.append(dict(quantity="M&C 2008 median u", subset="no age/distance",
                     n=len(u_mc), rho_raw="", p_raw=f"{k.pvalue:.2e}",
                     rho_partial="", ci_lo="", ci_hi="", excludes_zero="",
                     value=round(float(np.median(u_mc)), 3)))

    with open(pit_core.GATE3 / "selection_trends.csv", "w", newline="") as f:
        fields = ["quantity", "subset", "n", "rho_raw", "p_raw", "rho_partial",
                  "ci_lo", "ci_hi", "excludes_zero", "value"]
        wr = csv.DictWriter(f, fieldnames=fields, restval="")
        wr.writeheader()
        wr.writerows(rows)
    print(f"\nwrote {pit_core.GATE3/'selection_trends.csv'}")


if __name__ == "__main__":
    main()
