#!/usr/bin/env python3
"""
Gate 3, step 7: figure 4.

(a) What a plausible selection function could do to the deficit, before any
    fitting: prior-predictive distribution of Delta for M1--M3, with the
    physically-signed subset shaded and the observed value marked.
(b) The posterior on a_m. The physically-signed half-plane a_m > 0 is shaded;
    the posterior has no mass there.
(c) The identifiability map: Bayes factor against M0 with the symmetric prior
    and with the prior truncated to physical signs.

Outputs
-------
figures/fig4_selection.pdf, .png
"""

from __future__ import annotations

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import _paths  # noqa: F401,E402  (puts coding/core on sys.path)

import csv

import numpy as np

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

import pit_core
import selection as S

TAU = 1.0
COLOURS = {"M1": "#2b6cb0", "M2": "#b7791f", "M3": "#2f855a"}
LABELS = {"M1": r"M1: threshold in $m_{\max}$",
          "M2": r"M2: $+$ mass-dependent strength",
          "M3": r"M3: $+$ age, distance"}


def load_csv(name):
    return list(csv.DictReader(open(pit_core.GATE3 / name)))


def main():
    draws = np.load(pit_core.GATE3 / "selection_prior_draws.npz")
    delta_obs = float(draws["delta_obs"])
    bf = load_csv("selection_bf.csv")
    thr = load_csv("selection_evidence_threshold.csv")
    chain = np.load(pit_core.GATE3 / "selection_chain.npz")
    d = S.Data.weidner2013()
    grid = S.CloudGrid()

    fig, ax = plt.subplots(1, 3, figsize=(11.4, 3.7))

    # ---- (a) prior predictive ------------------------------------------- #
    bins = np.linspace(0, 1, 41)
    for model in ("M1", "M2", "M3"):
        x = draws[f"{model}_tau{TAU}"]
        ax[0].hist(x, bins=bins, density=True, histtype="step", lw=1.6,
                   color=COLOURS[model], label=LABELS[model])
    ax[0].axvline(delta_obs, color="k", lw=1.2, ls="--")
    ax[0].annotate(r"observed $\Delta=0.08$", xy=(delta_obs, 0.4),
                   xytext=(0.13, 1.9), fontsize=7,
                   arrowprops=dict(arrowstyle="->", lw=0.8))
    ax[0].axvline(0.5, color="0.6", lw=0.8, ls=":")
    ax[0].set_xlabel(r"predicted $\Delta={\rm median}(u\mid M_{\rm ecl}>10^3)$")
    ax[0].set_ylabel("prior-predictive density")
    ax[0].set_title("(a) what selection could do, before fitting", fontsize=8.5)
    ax[0].legend(fontsize=6.2, frameon=False, loc="upper right")

    # ---- (b) posterior on a_m ------------------------------------------- #
    for model in ("M1", "M2"):
        c = chain[f"{model}_tau{TAU}"]
        lik = S.SelectionLikelihood(d, grid, model=model)
        j = lik.coeffs.index("am")
        ax[1].hist(c[:, j], bins=np.linspace(-6, 4, 50), density=True,
                   histtype="step", lw=1.7, color=COLOURS[model],
                   label=LABELS[model])
    ax[1].axvspan(0, 4.2, color="0.85", zorder=0)
    ax[1].axvline(0, color="k", lw=1.0)
    ax[1].text(1.2, 0.32, "physical\ndirection", fontsize=7, color="0.35",
               ha="center")
    ax[1].set_xlim(-6, 4.2)
    ax[1].set_xlabel(r"$a_m$  (slope with respect to $\log m_{\max}$)")
    ax[1].set_ylabel("posterior density")
    ax[1].set_title(r"(b) the data demand $a_m<0$, not $a_m>0$", fontsize=8.5)
    ax[1].legend(fontsize=6.2, frameon=False, loc="upper left")

    # ---- (c) identifiability map ---------------------------------------- #
    handles = []
    taus = sorted({float(r["tau"]) for r in bf})
    for model in ("M1", "M2"):
        sel = sorted([r for r in bf if r["model"] == model],
                     key=lambda r: float(r["tau"]))
        x = [float(r["tau"]) for r in sel]
        h1, = ax[2].plot(x, [float(r["bf_vs_m0"]) for r in sel], "o-", ms=4,
                         lw=1.5, color=COLOURS[model])
        h2, = ax[2].plot(x, [float(r["bf_physical"]) for r in sel], "s--", ms=4,
                         lw=1.4, color=COLOURS[model], alpha=0.6)
        sel_t = [r for r in thr if r["model"] == model and r["bf_threshold"]]
        h3, = ax[2].plot([float(r["tau"]) for r in sel_t],
                         [float(r["bf_threshold"]) for r in sel_t], "^:",
                         ms=4, lw=1.4, color=COLOURS[model])
        handles += [(h1, f"{model}, symmetric prior"),
                    (h2, f"{model}, sign only"),
                    (h3, f"{model}, monotone threshold")]
    ax[2].axhline(1, color="k", lw=0.9, ls=":")
    ax[2].set_yscale("log")
    ax[2].set_xlabel(r"prior width $\tau$ on the coefficients")
    ax[2].set_ylabel(r"Bayes factor vs M0")
    ax[2].set_title("(c) sign is not enough: only the threshold prior decides",
                    fontsize=8.5)
    fig.legend([h for h, _ in handles], [t for _, t in handles],
               loc="lower center", ncol=3, fontsize=6, frameon=False,
               bbox_to_anchor=(0.5, -0.02))

    for a in ax:
        a.tick_params(labelsize=7)
        for s in ("top", "right"):
            a.spines[s].set_visible(False)

    fig.tight_layout(rect=(0, 0.10, 1, 1))
    fig.savefig(pit_core.FIG / "fig4_selection.pdf")
    fig.savefig(pit_core.FIG / "fig4_selection.png", dpi=200)
    print(f"wrote {pit_core.FIG/'fig4_selection.pdf'}")


if __name__ == "__main__":
    main()
