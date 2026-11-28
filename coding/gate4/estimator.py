#!/usr/bin/env python3
"""
Gate 4, step 2: the Weidner+2013 M_ecl estimator, and whether it is recovered.

For every cluster with a published census this module computes

    M_implied = c_v(m_lo, m_hi) * N_obs                 (count branch)
    M_implied = M_obs / f_mass,v(m_lo, m_hi)            (mass branch)

with c_v = <m>_v / [Phi_v(m_hi) - Phi_v(m_lo)] and the IMF taken from
coding/core/imf.py. The tabulated M_ecl is then *checked against* the
reconstruction. This is a gate: a cluster whose census does not reproduce the
published M_ecl is not allowed to enter the circularity model as an
estimator-derived mass, because we would be inventing the relation we are
trying to test.

Branch rule, fixed before any PIT was computed:

    |log10(M_implied / M_tabulated)| <= 0.15 dex   ->  "estimator"
    otherwise, or no census                        ->  "literature"

The 0.15 dex tolerance is 3x the largest rounding-plus-convention discrepancy
seen in the spot checks (0.05 dex) and is stated in the pre-registration.

Per-cluster M_ecl uncertainty follows W13's own error recipe (their §2): the
census error, 50% membership contamination as the lower limit, and "all stars
could be unresolved binaries" as the upper limit:

    M_lo = 0.5 (M_implied - M_err),   M_hi = 2 (M_implied + M_err)

Outputs
-------
results/gate4/estimator_validation.csv
"""

from __future__ import annotations

import csv
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import _paths  # noqa: F401,E402

import numpy as np

import imf
import pit_core
from counts import load_rows

GATE4 = pit_core.RESULTS / "gate4"
BRANCH_TOL = 0.15        # dex
DEFAULT_SIGMA = 0.30     # dex, used when the table quotes no error at all

FIELDS = ["uid", "name", "M_ecl", "m_max", "n_stars_raw", "kind", "N",
          "sigma_N", "m_lo", "m_hi", "M_implied", "ratio", "log_ratio",
          "branch", "sigma_logM", "n_candidates"]


def constant(m_lo, m_hi, kind="count"):
    """Mass per counted object (count branch) or inverse mass fraction (mass)."""
    if kind == "mass":
        return 1.0 / imf.mass_fraction(m_lo, m_hi)
    return imf.mean_mass() / float(np.atleast_1d(imf.cdf(m_hi) - imf.cdf(m_lo))[0])


def implied(entry):
    """M_ecl implied by one census entry under the currently configured IMF."""
    c = constant(entry["m_lo"], entry["m_hi"], entry["kind"])
    return entry["N"] * c, c


def _entries_by_uid():
    """Long-format parser output, grouped by uid."""
    out = {}
    for r in csv.DictReader(open(GATE4 / "counts_parsed.csv")):
        if r["kind"] in ("none", ""):
            out.setdefault(r["uid"], [])
            continue
        out.setdefault(r["uid"], []).append(dict(
            kind=r["kind"], N=float(r["N"]),
            sigma_N=float(r["sigma_N"]) if r["sigma_N"] else None,
            m_lo=float(r["m_lo"]), m_hi=float(r["m_hi"]),
            raw=r["n_stars_raw"]))
    return out


def _sigma_from_tabulated(r):
    m = float(r["M_ecl"])
    lo = float(r["M_ecl_err_lo"]) if r["M_ecl_err_lo"] else 0.0
    hi = float(r["M_ecl_err_hi"]) if r["M_ecl_err_hi"] else 0.0
    if not (lo or hi):
        return DEFAULT_SIGMA
    return 0.5 * (np.log10(m + hi) - np.log10(max(m - lo, 1e-3)))


def assign(variant="kroupa2002"):
    """Branch every W13 cluster; returns a list of dicts (one per cluster)."""
    imf.configure(variant)
    entries = _entries_by_uid()
    rows = load_rows()
    out = []
    for r in rows:
        cand = entries.get(r["uid"], [])
        m_tab = float(r["M_ecl"])
        best = None
        for e in cand:
            m_imp, c = implied(e)
            lr = np.log10(m_imp / m_tab)
            if best is None or abs(lr) < abs(best["log_ratio"]):
                best = dict(entry=e, M_implied=m_imp, c=c, log_ratio=lr)
        if best is None:
            out.append(dict(uid=r["uid"], name=r["name"], M_ecl=m_tab,
                            m_max=float(r["m_max"]),
                            n_stars_raw=r["n_stars_raw"], kind="none",
                            N=np.nan, sigma_N=np.nan, m_lo=np.nan,
                            m_hi=np.nan, M_implied=np.nan, ratio=np.nan,
                            log_ratio=np.nan, branch="literature",
                            sigma_logM=_sigma_from_tabulated(r),
                            n_candidates=0))
            continue

        e = best["entry"]
        est = abs(best["log_ratio"]) <= BRANCH_TOL
        if est:
            m_err = abs(best["c"] * (e["sigma_N"] or 0.0))
            lo = max(0.5 * (best["M_implied"] - m_err), 1e-3)
            hi = 2.0 * (best["M_implied"] + m_err)
            sig = 0.5 * (np.log10(hi) - np.log10(lo))
        else:
            sig = _sigma_from_tabulated(r)
        out.append(dict(uid=r["uid"], name=r["name"], M_ecl=m_tab,
                        m_max=float(r["m_max"]), n_stars_raw=r["n_stars_raw"],
                        kind=e["kind"], N=e["N"], sigma_N=e["sigma_N"],
                        m_lo=e["m_lo"], m_hi=e["m_hi"],
                        M_implied=best["M_implied"],
                        ratio=10 ** best["log_ratio"],
                        log_ratio=best["log_ratio"],
                        branch="estimator" if est else "literature",
                        sigma_logM=sig, n_candidates=len(cand)))
    return out


def main():
    GATE4.mkdir(parents=True, exist_ok=True)
    rows = assign("kroupa2002")

    with open(GATE4 / "estimator_validation.csv", "w", newline="") as f:
        wr = csv.DictWriter(f, fieldnames=FIELDS)
        wr.writeheader()
        for r in rows:
            wr.writerow({k: ("" if isinstance(r[k], float) and not np.isfinite(r[k])
                             else (f"{r[k]:.6g}" if isinstance(r[k], (int, float)) else r[k]))
                         for k in FIELDS})

    est = [r for r in rows if r["branch"] == "estimator"]
    lit = [r for r in rows if r["branch"] == "literature"]
    census = [r for r in rows if r["n_candidates"] > 0]
    within = [r for r in census if abs(r["log_ratio"]) <= BRANCH_TOL]
    hi = [r for r in rows if r["M_ecl"] > 1e3]

    print(f"clusters                 {len(rows)}")
    print(f"with a census            {len(census)}")
    print(f"  reproduced (<=0.15 dex) {len(within)}  ({len(within)/len(census):.0%})")
    print(f"branch estimator         {len(est)}")
    print(f"branch literature        {len(lit)}")
    print(f"M_ecl > 1e3              {len(hi)}  "
          f"(estimator {sum(r['branch']=='estimator' for r in hi)}, "
          f"literature {sum(r['branch']=='literature' for r in hi)})")
    print(f"sigma_logM  median       {np.median([r['sigma_logM'] for r in rows]):.3f} dex")

    print("\nfailures (census present, not reproduced):")
    for r in sorted([r for r in census if r["branch"] != "estimator"],
                    key=lambda x: -abs(x["log_ratio"])):
        print(f"  {r['uid']:5s} {r['name'][:22]:22s} M_tab={r['M_ecl']:8.0f} "
              f"M_imp={r['M_implied']:8.0f} ratio={r['ratio']:5.2f} "
              f"kind={r['kind']:5s} N={r['N']:7.0f} lo={r['m_lo']:.2f} "
              f"hi={r['m_hi']:.0f}  {r['n_stars_raw']}")

    print(f"\nwrote {GATE4/'estimator_validation.csv'}")


if __name__ == "__main__":
    main()
