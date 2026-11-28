#!/usr/bin/env python3
"""
Figure 1: the m_max-Mecl data against the random-sampling prediction.

The point of the figure is that the data do not move; the prediction does, but
not enough to change the verdict. Under every published IMF convention the
observed m_max sit systematically below the central band of the random-sampling
prediction. The only convention that brings them back inside is alpha = 2.7
above 1 M_sun, which is not a published form.

Outputs
-------
figures/fig1_baseline.pdf, .png
"""

from __future__ import annotations

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import _paths  # noqa: F401,E402  (puts coding/core on sys.path)

import csv
from pathlib import Path

import numpy as np

import imf
from baseline import sample_clusters

ROOT = Path(__file__).resolve().parents[2]
DATA = ROOT / "data"
RESULTS = ROOT / "results"
CACHE = RESULTS / "cache"
FIG = ROOT / "figures"


def load_primary():
    rows = [r for r in csv.DictReader(open(DATA / "unified_clusters.csv"))
            if r["catalogue"] == "Weidner2013" and r["keep"] == "True"]
    return (np.array([float(r["M_ecl"]) for r in rows]),
            np.array([float(r["m_max"]) for r in rows]),
            np.array([("low_error" in r["flags"]) for r in rows]))


def band(variant, edges):
    cache = CACHE / f"rs_cloud_{variant}.npz"
    if not cache.exists():
        CACHE.mkdir(parents=True, exist_ok=True)
        imf.configure(variant)
        mass, mmax = sample_clusters(500_000)
        np.savez_compressed(cache, mass=mass, mmax=mmax)
    d = np.load(cache)
    mass, mmax = d["mass"], d["mmax"]
    idx = np.digitize(mass, edges) - 1
    out = []
    for i in range(len(edges) - 1):
        sel = mmax[idx == i]
        if sel.size < 40:
            continue
        out.append((np.sqrt(edges[i] * edges[i + 1]),
                    *np.quantile(sel, [1 / 6, 0.5, 5 / 6])))
    return np.array(out)


def main():
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    m, mm, low = load_primary()
    edges = np.logspace(0, 6, 30)

    fig, ax = plt.subplots(figsize=(6.6, 4.9))
    styles = {
        "kroupa2002": ("#2b6cb0", "-", r"Kroupa 2002, $\alpha_3=2.35$ (W13)"),
        "kroupa2001": ("#2f855a", "--", r"Kroupa 2001, $\alpha_3=2.30$"),
        "kroupa2001_4seg": ("#b5432f", ":", r"Illustrative: $\alpha_4=2.7$ above $1\,M_\odot$"),
    }
    for variant, (c, ls, lab) in styles.items():
        b = band(variant, edges)
        ax.fill_between(b[:, 0], b[:, 1], b[:, 3], color=c, alpha=0.11, lw=0)
        ax.plot(b[:, 0], b[:, 2], ls, color=c, lw=1.8, label=lab)
        ax.plot(b[:, 0], b[:, 1], ls, color=c, lw=0.8, alpha=0.7)
        ax.plot(b[:, 0], b[:, 3], ls, color=c, lw=0.8, alpha=0.7)

    ax.scatter(m[~low], mm[~low], s=16, c="k", alpha=0.55, lw=0,
               label="clusters (W13 Table 4)")
    ax.scatter(m[low], mm[low], s=22, facecolors="none", edgecolors="k",
               lw=0.7, label="low-error subsample")

    ax.plot([1, 3e5], [1, 3e5], color="grey", lw=0.7, ls=":",
            label=r"$m_{\max}=M_{\rm ecl}$")

    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlim(1, 4e5)
    ax.set_ylim(0.3, 300)
    ax.set_xlabel(r"$M_{\rm ecl}$  [$M_\odot$]")
    ax.set_ylabel(r"$m_{\max}$  [$M_\odot$]")
    ax.legend(fontsize=7, loc="lower right", frameon=False)
    ax.set_title("Central two-thirds intervals for stochastic sampling", fontsize=9)
    fig.tight_layout()
    fig.savefig(FIG / "fig1_baseline.pdf")
    fig.savefig(FIG / "fig1_baseline.png", dpi=220)
    print("wrote", FIG / "fig1_baseline.pdf")


if __name__ == "__main__":
    main()
