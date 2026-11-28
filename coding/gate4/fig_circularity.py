#!/usr/bin/env python3
"""
Gate 4, step 6: figure 5.

(a) The estimator is recovered: M_ecl reconstructed from the published census
    against the tabulated value. This is the gate that licenses everything else.
(b) The null distribution of the published statistic once M_ecl is derived
    (M0), and of the corrected statistic (M1), with the observed values. This is
    the quantitative answer: the circularity shifts the null, but not by enough.
(c) The PIT itself, before and after, for the 55 clusters that carry the
    verdict.

Outputs
-------
figures/fig5_circularity.pdf, .png
"""

from __future__ import annotations

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import _paths  # noqa: F401,E402

import csv

import numpy as np

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

import pit_core

GATE4 = pit_core.RESULTS / "gate4"
C = {"M0": "#4a5568", "M0p": "#b7791f", "M1w": "#2f855a", "M1": "#2b6cb0",
     "obs": "#b5432f"}


def rows(name):
    return list(csv.DictReader(open(GATE4 / name)))


def main():
    val = rows("estimator_validation.csv")
    nulls = np.load(GATE4 / "recovery_null.npz")
    pit = rows("pit_circularity.csv")
    per = rows("pit_per_cluster.csv")

    def get(model, truth="kroupa2002"):
        return next(r for r in pit if r["truth"] == truth and r["model"] == model)

    m0, m0p = get("M0_baseline"), get("M0p_heteroscedastic")
    m1w, m1 = get("M1_fixed_bw"), get("M1_estimator_consistent")

    fig, ax = plt.subplots(1, 3, figsize=(11.4, 3.7))

    # ---- (a) estimator recovery -------------------------------------------- #
    a = ax[0]
    est = [r for r in val if r["branch"] == "estimator"]
    lit = [r for r in val if r["branch"] == "literature" and r["M_implied"]]
    lim = (1, 1e4)
    a.fill_between(lim, [l / 10 ** 0.15 for l in lim],
                   [l * 10 ** 0.15 for l in lim], color="#cbd5e0", alpha=.5,
                   lw=0, zorder=0)
    a.plot(lim, lim, "k-", lw=1, zorder=1)
    a.scatter([float(r["M_ecl"]) for r in est],
              [float(r["M_implied"]) for r in est], s=14, color=C["M1"],
              zorder=3, label=f"estimator branch ({len(est)})")
    a.scatter([float(r["M_ecl"]) for r in lit],
              [float(r["M_implied"]) for r in lit], s=18, facecolor="none",
              edgecolor=C["obs"], lw=1, zorder=3,
              label=f"literature branch, census available ({len(lit)})")
    a.set_xscale("log"); a.set_yscale("log")
    a.set_xlim(lim); a.set_ylim(lim)
    a.set_xlabel(r"$M_{\rm ecl}$ tabulated [$M_\odot$]")
    a.set_ylabel(r"$M_{\rm ecl}$ from the census [$M_\odot$]")
    a.set_title("(a) Census mass reconstruction", fontsize=9)
    a.text(1.6, 4e3, "shaded: $\\pm0.15$ dex", fontsize=6.5, color="#4a5568")
    a.legend(fontsize=6.2, frameon=False, loc="lower right")

    # ---- (b) null distributions -------------------------------------------- #
    b = ax[1]
    cases = [("M0: baseline", "null_published", float(m0["delta_1e3"]), C["M0"]),
             ("M0$'$: cluster-specific uncertainties", "null_published_het", float(m0p["delta_1e3"]), C["M0p"]),
             ("M1: both adjustments", "null_corrected", float(m1["delta_1e3"]), C["M1"])]
    for k, (label, key, obs, col) in enumerate(cases):
        y = len(cases) - 1 - k
        d = nulls[key]
        lo, med, hi = np.percentile(d, [5, 50, 95])
        b.plot([lo, hi], [y, y], color=col, lw=3, alpha=.45, solid_capstyle="round")
        b.plot([med], [y], "o", color=col, ms=5)
        b.plot([obs], [y], "*", color=C["obs"], ms=9, zorder=4)
        b.text(0.02, y + 0.18, label, fontsize=6.6, color=col)
    b.axvline(0.5, color="k", ls=":", lw=1)
    b.axvline(0.434, color="#718096", ls="-.", lw=0.9, alpha=.8)
    b.text(0.438, 0.42, "median threshold", rotation=90, fontsize=5.6,
           color="#718096", va="bottom")
    b.set_yticks([])
    b.set_ylim(-0.55, len(cases) - 0.3)
    b.set_xlim(0, 0.66)
    b.set_xlabel(r"$\Delta={\rm median}(u\mid M_{\rm ecl}>10^3\,M_\odot)$")
    b.set_title("(b) Observed and null medians", fontsize=9)
    b.text(0.02, -0.48, "bars: 5–95% null  •  median  $\\star$ observed",
           fontsize=6.0, color="#4a5568")

    # ---- (c) PIT before / after -------------------------------------------- #
    c = ax[2]
    m = np.array([float(r["M_ecl"]) for r in per])
    u0 = np.array([float(r["u_M0"]) for r in per])
    u1 = np.array([float(r["u_M1"]) for r in per])
    sel = m > 1e3
    grid = np.linspace(0, 1, 200)
    for u, col, lab in ((u0, C["M0"], f"M0, $\\Delta$={np.median(u0[sel]):.3f}"),
                        (u1, C["M1"], f"M1, $\\Delta$={np.median(u1[sel]):.3f}")):
        ecdf = np.searchsorted(np.sort(u[sel]), grid, side="right") / sel.sum()
        c.plot(grid, ecdf, color=col, lw=1.8, label=lab)
    c.plot([0, 1], [0, 1], "k:", lw=1)
    c.set_xlabel(r"$u_i$ (55 clusters with $M_{\rm ecl}>10^3\,M_\odot$)")
    c.set_ylabel("cumulative fraction")
    c.set_title("(c) High-mass conditional percentiles", fontsize=9)
    c.legend(fontsize=6.6, frameon=False, loc="upper left")

    fig.tight_layout()
    fig.savefig(pit_core.FIG / "fig5_circularity.pdf")
    fig.savefig(pit_core.FIG / "fig5_circularity.png", dpi=200)
    print(f"wrote {pit_core.FIG/'fig5_circularity.pdf'}")


if __name__ == "__main__":
    main()
