#!/usr/bin/env python3
"""
Gate 5, step 11: figure 6.

(a) Joint IMF parameter posteriors for H0, H1 and H2.
(b) Prior and posterior for beta under H2.
(c) High-mass median PIT with 68% intervals and the preregistered median threshold.
(d) PIT cumulative distributions pooled over clusters and posterior draws.

Outputs
-------
figures/fig6_bayes.pdf, .png
"""

from __future__ import annotations

import csv
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import _paths  # noqa: F401,E402

import numpy as np

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

import pit_core
import engine as E
import models as M
import gate5_fit as F

C = {"H0": "#4a5568", "H1": "#b7791f", "H2": "#2b6cb0", "H0age": "#2f855a"}
MODELS = ("H0", "H1", "H2", "H0age")


def _fmt_bf(x):
    if x >= 1e4 or x < 1e-3:
        e = int(np.floor(np.log10(x)))
        return f"{x / 10 ** e:.1f}e{e}"
    return f"{x:.3g}"


def rows(name):
    with open(E.OUT / name) as f:
        return list(csv.DictReader(f))


def ellipse(ax, x, y, colour, label=None, n=1.52, ls="-"):
    mu = np.array([x.mean(), y.mean()])
    cov = np.cov(np.vstack([x, y]))
    w, v = np.linalg.eigh(cov)
    order = w.argsort()[::-1]
    w, v = w[order], v[:, order]
    t = np.linspace(0, 2 * np.pi, 200)
    xy = (v @ (np.sqrt(w)[:, None] * n * np.vstack([np.cos(t), np.sin(t)]))) + mu[:, None]
    ax.plot(xy[0], xy[1], color=colour, lw=1.4, ls=ls, label=label)


def main():
    full = E.load_w13()
    base = full.age <= 5.0
    sample = full.subset(base)
    grid = E.NodeGrid(full).subset(base)
    ev = {r["model"]: r for r in rows("evidence.csv")}
    pred = {r["model"]: r for r in rows("predictive.csv")}
    pit = np.load(E.OUT / "pit_age5.npz")

    fig, ax = plt.subplots(1, 4, figsize=(14.4, 3.6))

    # ---- (a) alpha vs log M_up -------------------------------------------- #
    a = ax[0]
    for name in ("H0", "H1", "H2"):
        _, ch = F.load_fit(name, sample, grid)
        # Rasterize the dense point clouds in PDF output; keep labels and ellipses vector.
        a.scatter(ch[::3, 0], ch[::3, 1], s=2, color=C[name], alpha=0.06, lw=0,
                  rasterized=True)
        ellipse(a, ch[:, 0], ch[:, 1], C[name], label=name)
    a.set_xlabel(r"$\alpha$ (high-mass slope)")
    a.set_ylabel(r"$\log_{10}(M_{\rm up}/M_\odot)$")
    a.legend(frameon=False, fontsize=8, loc="upper right")
    a.set_title("(a) Joint IMF parameter posteriors", fontsize=9, loc="left")

    # ---- (b) beta ---------------------------------------------------------- #
    b = ax[1]
    _, ch2 = F.load_fit("H2", sample, grid)
    beta = ch2[:, 2]
    b.hist(beta, bins=45, density=True, color=C["H2"], alpha=0.55, lw=0,
           label="posterior")
    bb = np.linspace(-0.6, 1.05, 400)
    b.plot(bb, np.exp([M.BETA.logpdf(x) for x in bb]), color="k", lw=1.2,
           ls="--", label="prior")
    b.axvline(0.0, color="k", lw=0.8)
    b.set_xlabel(r"$\beta=d\log M_{\rm up}/d\log M_{\rm ecl}$")
    b.set_ylabel("density")
    b.legend(frameon=False, fontsize=8)
    q = np.percentile(beta, [16, 50, 84])
    b.set_title(rf"(b) $\beta={q[1]:.2f}^{{+{q[2]-q[1]:.2f}}}_{{-{q[1]-q[0]:.2f}}}$",
                fontsize=9, loc="left")

    # ---- (c) Delta_pp ------------------------------------------------------ #
    c = ax[2]
    for i, name in enumerate(MODELS):
        p = pred[name]
        lo, mid, hi = (float(p["delta_q16"]), float(p["delta_q50"]),
                       float(p["delta_q84"]))
        c.errorbar(mid, i, xerr=[[mid - lo], [hi - mid]], fmt="o", color=C[name],
                   ms=6, capsize=3, lw=1.5)
        bf = float(ev[name]["bf_vs_H0"])
        c.text(0.54, i, f"BF={_fmt_bf(bf)}", ha="left", va="center", fontsize=7.5)
    c.axvline(0.434, color="#b5432f", ls="--", lw=1)
    c.text(0.443, 3.62, "Threshold: 0.434", fontsize=6.5, va="top",
           color="#b5432f")
    c.set_yticks(range(len(MODELS)))
    c.set_yticklabels(MODELS, fontsize=8)
    c.set_ylim(-0.6, 3.85)
    c.set_xlim(0.28, 0.68)
    c.set_xlabel(r"$\Delta_{\rm pp}$ (median $u$, $M_{\rm ecl}>10^3\,M_\odot$)")
    c.set_title("(c) High-mass median PIT", fontsize=9, loc="left")

    # ---- (d) PIT CDF ------------------------------------------------------- #
    d = ax[3]
    for name in MODELS:
        u = np.sort(pit[f"u_{name}"].ravel())
        d.plot(u, np.linspace(0, 1, len(u)), color=C[name], lw=1.3, label=name)
    d.plot([0, 1], [0, 1], color="k", lw=0.8)
    d.set_xlabel("PIT value $u$")
    d.set_ylabel("cumulative fraction")
    d.set_xlim(0, 1)
    d.set_ylim(0, 1)
    d.legend(frameon=False, fontsize=8, loc="lower right")
    d.set_title("(d) Pooled PIT distributions", fontsize=9, loc="left")

    fig.tight_layout()
    for ext in ("pdf", "png"):
        fig.savefig(pit_core.FIG / f"fig6_bayes.{ext}", dpi=300,
                    bbox_inches="tight")
    print(f"wrote {pit_core.FIG/'fig6_bayes.pdf'} and .png")


if __name__ == "__main__":
    main()
