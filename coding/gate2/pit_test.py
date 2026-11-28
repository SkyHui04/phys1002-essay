#!/usr/bin/env python3
"""
A binning-free test of the random-sampling hypothesis.

For each observed cluster i with mass M_i and most-massive star m_i, define

    u_i = F( m_i | M_i )

where F(.|M) is the distribution of m_max for clusters of mass M under random
sampling. If random sampling is correct and the masses are right, the u_i are
iid Uniform(0,1). Any departure from uniformity is evidence against the null,
and the *shape* of the departure says which way it fails:

    u_i near 0  ->  observed m_max is too low for its cluster mass
    u_i near 1  ->  observed m_max is too high

F(.|M) is estimated from the Monte Carlo cloud of coding/gate2/baseline.py by a
Gaussian kernel in log M, with bandwidth equal to the median fractional mass
error of the sample.

The test is repeated across every IMF convention in imf.VARIANTS, across the
kernel bandwidth, and across two subsamples. See
contexts/3-gate2-data-and-baseline.md for the interpretation.

Outputs
-------
results/gate2/pit_summary.csv        one row per IMF variant, adopted bandwidth
results/gate2/pit_robustness.csv     long format: variant x variation
results/gate2/pit_weidner2013.csv    per-cluster u for every variant
figures/fig2_pit.pdf, .png
"""

from __future__ import annotations

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import _paths  # noqa: F401,E402  (puts coding/core on sys.path)

import csv

import numpy as np

import imf
from pit_core import (BANDWIDTHS, FIG, GATE2, get_simulation, load_primary,
                      pit_values, summarise)

__all__ = ["main"]


def main():
    FIG.mkdir(exist_ok=True)
    rows, m, mm, low = load_primary()

    rel = [0.5 * (float(r["M_ecl_err_lo"] or 0) + float(r["M_ecl_err_hi"] or 0)) / float(r["M_ecl"])
           for r in rows if (r["M_ecl_err_lo"] or r["M_ecl_err_hi"])]
    bw = float(np.median(np.log10(1.0 + np.array(rel))))
    print(f"observed clusters: {len(m)}   low-error: {low.sum()}   "
          f"M_ecl>50: {(m > 50).sum()}")
    print(f"adopted bandwidth: {bw:.3f} dex")

    variants = list(imf.VARIANTS)
    summary, robust, store = [], [], {}

    for variant in variants:
        mean = imf.configure(variant)
        mass_sim, mmax_sim = get_simulation(variant)
        u = pit_values(m, mm, mass_sim, mmax_sim, bw)
        store[variant] = u
        s = dict(variant=variant, mean_mass=round(mean, 4), **summarise(u))
        summary.append(s)
        print(f"\n[{variant}] <m>={mean:.4f}  D={s['D']:.4f}  p={s['p']:.2e}  "
              f"median u={s['median_u']:.3f}")

        for b in BANDWIDTHS:
            robust.append(dict(variant=variant, variation=f"bandwidth {b:.2f}",
                               **summarise(pit_values(m, mm, mass_sim, mmax_sim, b))))
        robust.append(dict(variant=variant, variation="low-error subsample",
                           **summarise(pit_values(m[low], mm[low], mass_sim, mmax_sim, bw))))
        robust.append(dict(variant=variant, variation="M_ecl > 50",
                           **summarise(pit_values(m[m > 50], mm[m > 50],
                                                  mass_sim, mmax_sim, bw))))

    fields = ["variant", "mean_mass", "n", "D", "p", "median_u",
              "frac_below_1_6", "frac_above_5_6"]
    with open(GATE2 / "pit_summary.csv", "w", newline="") as f:
        wr = csv.DictWriter(f, fieldnames=fields)
        wr.writeheader()
        wr.writerows(summary)

    with open(GATE2 / "pit_robustness.csv", "w", newline="") as f:
        wr = csv.DictWriter(f, fieldnames=["variant", "variation", "n", "D", "p",
                                           "median_u", "frac_below_1_6", "frac_above_5_6"])
        wr.writeheader()
        wr.writerows(robust)

    with open(GATE2 / "pit_weidner2013.csv", "w", newline="") as f:
        wr = csv.writer(f)
        wr.writerow(["uid", "name", "M_ecl", "m_max"] + [f"u_{v}" for v in variants])
        for i, r in enumerate(rows):
            wr.writerow([r["uid"], r["name"], r["M_ecl"], r["m_max"]]
                        + [f"{store[v][i]:.6f}" for v in variants])

    # ---- figure -------------------------------------------------------------
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    show = ["kroupa2002", "kroupa2001", "kroupa2002_m0.1", "kroupa2001_4seg"]
    colours = {"kroupa2002": "#2b6cb0", "kroupa2001": "#2f855a",
               "kroupa2002_m0.1": "#b7791f", "kroupa2001_4seg": "#b5432f"}
    names = {"kroupa2002": r"Kroupa 2002, $\alpha_2$=2.35, 0.01–150",
             "kroupa2001": r"Kroupa 2001, $\alpha_2$=2.3, 0.01–150",
             "kroupa2002_m0.1": r"Kroupa 2002, 0.10–150",
             "kroupa2001_4seg": r"$\alpha$=2.7 above 1 (not standard)"}

    fig, ax = plt.subplots(1, 2, figsize=(10.0, 4.1))
    for v in show:
        s = next(x for x in summary if x["variant"] == v)
        ax[0].hist(store[v], bins=10, range=(0, 1), density=True, histtype="step",
                   lw=1.7, color=colours[v],
                   label=f"{names[v]}\n$D$={s['D']:.3f}, $p$={s['p']:.1e}")
    ax[0].axhline(1.0, color="k", ls="--", lw=1)
    ax[0].set_xlabel(r"$u_i = F(m_{\max,i}\,|\,M_{{\rm ecl},i})$")
    ax[0].set_ylabel("density")
    ax[0].set_title("PIT across IMF conventions", fontsize=9)
    ax[0].legend(fontsize=6.2, frameon=False)

    for v in show:
        rows_v = [r for r in robust if r["variant"] == v and r["variation"].startswith("bandwidth")]
        ax[1].plot([float(r["variation"].split()[1]) for r in rows_v],
                   [r["p"] for r in rows_v], "o-", ms=3.5, lw=1.4, color=colours[v])
    ax[1].axhline(0.05, color="k", ls=":", lw=1)
    ax[1].set_yscale("log")
    ax[1].set_xlabel("kernel bandwidth [dex]")
    ax[1].set_ylabel("KS $p$-value")
    ax[1].set_title("Robustness to the kernel bandwidth", fontsize=9)

    fig.tight_layout()
    fig.savefig(FIG / "fig2_pit.pdf")
    fig.savefig(FIG / "fig2_pit.png", dpi=200)
    print(f"\nwrote {FIG/'fig2_pit.pdf'}")


if __name__ == "__main__":
    main()
