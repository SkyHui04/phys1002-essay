#!/usr/bin/env python3
"""
Gate 4, step 4: the estimator-consistent PIT.

M0   baseline:      u_i = F(m_max,i | M_ecl,i), cloud M = true mass, bw 0.249
M0'  heteroscedastic: same, per-cluster sigma_i from W13's error recipe
M1   estimator-consistent: the model's mass is built from its own star counts
     with cluster i's own census limits, then u_i = F(m_max,i | M_inf,i)
M2   mismatch diagnostic: truth cloud != IMF used inside the estimator

Everything is defined in doc/gate4-preregistration.md §4–§5. The statistic is
Delta = median(u | M_ecl > 1e3), n = 55, tabulated M_ecl for the bin.

Outputs
-------
results/gate4/pit_circularity.csv     one row per (truth, inference, model)
results/gate4/pit_per_cluster.csv     per-cluster u under M0, M0', M1
"""

from __future__ import annotations

import csv
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import _paths  # noqa: F401,E402

import numpy as np
from scipy import stats

import estimator as E
import gate4_cloud
import imf
import pit_core

GATE4 = pit_core.RESULTS / "gate4"
HI = 1e3
HI2 = 300.0
BOOT = 4000


# --------------------------------------------------------------------------- #
# kernels
# --------------------------------------------------------------------------- #
def cdf_fixed_bw(log_mass, mmax, log_m, m_max, bw):
    w = np.exp(-0.5 * ((log_mass - log_m) / bw) ** 2)
    return float(np.sum(w * (mmax <= m_max)) / w.sum())


def cdf_het(log_mass, mmax, log_m, m_max, sigma):
    """Gaussian kernel with a per-cluster bandwidth."""
    w = np.exp(-0.5 * ((log_mass - log_m) / sigma) ** 2)
    s = w.sum()
    return float(np.sum(w * (mmax <= m_max)) / s) if s > 0 else np.nan


# --------------------------------------------------------------------------- #
# estimator applied to the model
# --------------------------------------------------------------------------- #
def model_masses(rows, counts, thresholds, mabove, mass_thresholds):
    """log10 M_inf for every (data cluster, simulated cluster) pair.

    Returns a (n_data, n_sim) array; NaN where the census is empty, which the
    kernel weight treats as zero. Uses each data cluster's own census limits,
    so this is eq. (4) of the pre-registration.
    """
    th = np.asarray(thresholds, float)
    mth = np.asarray(mass_thresholds, float)
    out = np.full((len(rows), counts.shape[0]), np.nan)
    for i, r in enumerate(rows):
        if r["branch"] != "estimator":
            continue
        ilo = int(np.argmin(np.abs(th - r["m_lo"])))
        ihi = int(np.argmin(np.abs(th - r["m_hi"])))
        if r["kind"] == "mass":
            k = int(np.argmin(np.abs(mth - r["m_lo"])))
            m_obs = mabove[:, k]
            m_inf = m_obs / imf.mass_fraction(r["m_lo"], r["m_hi"])
        else:
            n = counts[:, ilo] - counts[:, ihi]
            c = imf.mean_mass() / float(
                np.atleast_1d(imf.cdf(r["m_hi"]) - imf.cdf(r["m_lo"]))[0])
            m_inf = c * n
        with np.errstate(divide="ignore"):
            out[i] = np.where(m_inf > 0, np.log10(np.maximum(m_inf, 1e-30)), -np.inf)
    return out


def delta(u, m_ecl, threshold=HI):
    sel = m_ecl > threshold
    return float(np.median(u[sel]))


def f_explained(d_corr, d_base):
    return (d_corr - d_base) / (0.5 - d_base)


# --------------------------------------------------------------------------- #
# one (truth, inference) pair
# --------------------------------------------------------------------------- #
def estimator_pit(rows, log_minf, mmax, mm, m, sig):
    """u_i = F(m_max,i | M_inf,i) with cluster i's own estimator and bandwidth."""
    u = np.empty(len(rows))
    for i in range(len(rows)):
        if rows[i]["branch"] != "estimator":
            u[i] = np.nan                      # filled from the baseline below
            continue
        lm = log_minf[i]
        ok = np.isfinite(lm)
        if not ok.any():
            u[i] = np.nan
            continue
        w = np.exp(-0.5 * ((lm[ok] - np.log10(m[i])) / sig[i]) ** 2)
        s = w.sum()
        u[i] = np.sum(w * (mmax[ok] <= mm[i])) / s if s > 0 else np.nan
    return u


def wmedian(values, w):
    o = np.argsort(values)
    v, ww = np.asarray(values, float)[o], np.asarray(w, float)[o]
    c = np.cumsum(ww)
    return float(np.interp(0.5 * c[-1], c, v))


def analyse(v_truth, v_infer, tag, rows=None, keep_per_cluster=False):
    mass, mmax, counts, th, mabove, mth = gate4_cloud.get(v_truth)
    imf.configure(v_infer)

    if rows is None:
        rows = E.assign(v_infer)
    m = np.array([r["M_ecl"] for r in rows])
    mm = np.array([r["m_max"] for r in rows])
    sig = np.array([r["sigma_logM"] for r in rows])
    log_mass = np.log10(np.maximum(mass, 1e-30))

    u0 = np.array([cdf_fixed_bw(log_mass, mmax, np.log10(m[i]), mm[i],
                                pit_core.DEFAULT_BW) for i in range(len(rows))])
    u1 = np.array([cdf_het(log_mass, mmax, np.log10(m[i]), mm[i], sig[i])
                   for i in range(len(rows))])

    log_minf = model_masses(rows, counts, th, mabove, mth)
    u2 = estimator_pit(rows, log_minf, mmax, mm, m, sig)
    u2[~np.isfinite(u2)] = u1[~np.isfinite(u2)]

    # weighted-median predicted m_max under each conditioning, for the
    # observed/predicted ratio quoted in the paper
    pred0 = np.empty(len(rows))
    pred1 = np.empty(len(rows))
    for i in range(len(rows)):
        w0 = np.exp(-0.5 * ((log_mass - np.log10(m[i])) / pit_core.DEFAULT_BW) ** 2)
        pred0[i] = wmedian(mmax, w0)
        if rows[i]["branch"] == "estimator" and np.isfinite(log_minf[i]).any():
            lm = log_minf[i]
            ok = np.isfinite(lm)
            w1 = np.exp(-0.5 * ((lm[ok] - np.log10(m[i])) / sig[i]) ** 2)
            pred1[i] = wmedian(mmax[ok], w1)
        else:
            pred1[i] = pred0[i]
    # same estimator, but the adopted global bandwidth: isolates the change of
    # conditioning variable from the change of smoothing (post-hoc diagnostic,
    # see the amendment in doc/gate4-preregistration.md §9)
    u3 = estimator_pit(rows, log_minf, mmax, mm, m,
                       np.full(len(rows), pit_core.DEFAULT_BW))
    u3[~np.isfinite(u3)] = u0[~np.isfinite(u3)]

    rng = np.random.default_rng(20261124)
    sel = m > HI
    idx = np.where(sel)[0]
    boot = np.array([np.median(u2[rng.choice(idx, idx.size)])
                     for _ in range(BOOT)])
    boot3 = np.array([np.median(u3[rng.choice(idx, idx.size)])
                      for _ in range(BOOT)])

    out = []
    for name, u in (("M0_baseline", u0), ("M0p_heteroscedastic", u1),
                    ("M1_estimator_consistent", u2),
                    ("M1_fixed_bw", u3)):
        s = pit_core.summarise(u)
        out.append(dict(tag=tag, truth=v_truth, inference=v_infer, model=name,
                        **s, delta_1e3=round(delta(u, m), 4),
                        delta_300=round(delta(u, m, HI2), 4),
                        delta_shift=round(delta(u, m) - delta(u0, m), 4),
                        f_explained=round(f_explained(delta(u, m),
                                                      delta(u0, m)), 4)))
    boot_rows_out = []
    for name, b in (("M1_estimator_consistent", boot), ("M1_fixed_bw", boot3)):
        boot_rows_out.append(dict(
            tag=tag, truth=v_truth, inference=v_infer, model=name,
            delta_1e3=round(delta(u2 if name.startswith("M1_estimator") else u3, m), 4),
            boot_lo=round(float(np.percentile(b, 2.5)), 4),
            boot_hi=round(float(np.percentile(b, 97.5)), 4)))
    return out, (u0, u1, u2, u3), rows, m, mm, boot_rows_out, (pred0, pred1)


def main():
    GATE4.mkdir(parents=True, exist_ok=True)
    results, per_cluster, boot_rows = [], None, []

    # --- M0 / M0' / M1 on the adopted IMF ------------------------------------
    rows = E.assign(imf.DEFAULT)
    out, us, rows, m, mm, boots, preds = analyse(imf.DEFAULT, imf.DEFAULT,
                                                 "self_consistent", rows=rows)
    results += out
    boot_rows += boots
    u0, u1, u2, u3 = us
    per_cluster = (rows, m, mm, u0, u1, u2, u3, preds)

    # --- systematics: other primary conventions ------------------------------
    for v in ("kroupa2001", "kroupa2002_m0.1", "salpeter"):
        r_v = E.assign(v)
        o, _, _, _, _, b, _ = analyse(v, v, "self_consistent", rows=r_v)
        results += o
        boot_rows += b

    # --- M2: wrong IMF inside the estimator ---------------------------------
    for v_truth in ("kroupa2001_4seg", "kroupa2002_m0.1"):
        o, _, _, _, _, b, _ = analyse(v_truth, imf.DEFAULT, "mismatch")
        results += o
        boot_rows += b

    # ---- write --------------------------------------------------------------
    fields = ["tag", "truth", "inference", "model", "n", "D", "p", "median_u",
              "frac_below_1_6", "frac_above_5_6", "delta_1e3", "delta_300",
              "delta_shift", "f_explained"]
    with open(GATE4 / "pit_circularity.csv", "w", newline="") as f:
        wr = csv.DictWriter(f, fieldnames=fields, extrasaction="ignore")
        wr.writeheader()
        wr.writerows(results)

    with open(GATE4 / "delta_null.csv", "w", newline="") as f:
        wr = csv.DictWriter(f, fieldnames=list(boot_rows[0].keys()))
        wr.writeheader()
        wr.writerows(boot_rows)

    rows, m, mm, u0, u1, u2, u3, (pred0, pred1) = per_cluster
    with open(GATE4 / "pit_per_cluster.csv", "w", newline="") as f:
        wr = csv.writer(f)
        wr.writerow(["uid", "name", "M_ecl", "m_max", "branch", "kind",
                     "m_lo", "m_hi", "sigma_logM", "u_M0", "u_M0p", "u_M1",
                     "u_M1_bw", "mmax_pred_M0", "mmax_pred_M1"])
        for i, r in enumerate(rows):
            wr.writerow([r["uid"], r["name"], f"{r['M_ecl']:.1f}",
                         f"{r['m_max']:.2f}", r["branch"], r["kind"],
                         "" if not np.isfinite(r["m_lo"]) else f"{r['m_lo']:.3f}",
                         "" if not np.isfinite(r["m_hi"]) else f"{r['m_hi']:.1f}",
                         f"{r['sigma_logM']:.3f}",
                         f"{u0[i]:.4f}", f"{u1[i]:.4f}", f"{u2[i]:.4f}",
                         f"{u3[i]:.4f}", f"{pred0[i]:.2f}", f"{pred1[i]:.2f}"])

    # ---- headline -----------------------------------------------------------
    print(f"{'tag':14s} {'truth':17s} {'model':24s} {'n':>4s} {'D':>6s} "
          f"{'p':>9s} {'med u':>6s} {'D1e3':>6s} {'f_exp':>6s}")
    for r in results:
        print(f"{r['tag']:14s} {r['truth']:17s} {r['model']:24s} {r['n']:4d} "
              f"{r['D']:6.3f} {r['p']:9.2e} {r['median_u']:6.3f} "
              f"{r['delta_1e3']:6.3f} {r['f_explained']:6.2f}")

    print("\nbootstrap 95% CI on Delta_corr (M1):")
    for b in boot_rows:
        print(f"  {b['tag']:14s} {b['truth']:17s} "
              f"Delta={b['delta_1e3']:.3f} [{b['boot_lo']:.3f},{b['boot_hi']:.3f}]")

    # diagnostics (§6.1-6.3)
    sel = m > HI
    est = np.array([r["branch"] == "estimator" for r in rows])
    lo = np.array([r["m_lo"] for r in rows])
    for label, shift in (("M1 - M0  (bandwidth + estimator)", u2 - u0),
                         ("M1 - M0p (estimator only)", u2 - u1),
                         ("M1w - M0 (estimator only, bw fixed)", u3 - u0)):
        use = sel & est & np.isfinite(shift)
        rho, p = stats.spearmanr(lo[use], shift[use])
        print(f"\ndiagnostic shift {label:34s} rho(shift, m_lo) = {rho:+.3f} "
              f"(p={p:.3f}, n={use.sum()})")
    for name, mask in (("estimator branch", sel & est),
                       ("literature branch", sel & ~est)):
        print(f"  {name:18s} n={mask.sum():2d} "
              f"Delta_M0={np.median(u0[mask]):.3f} "
              f"Delta_M0p={np.median(u1[mask]):.3f} "
              f"Delta_M1={np.median(u2[mask]):.3f} "
              f"Delta_M1w={np.median(u3[mask]):.3f}")

    # split by W13's own low_error flag (§6.2)
    flags = {}
    for r in csv.DictReader(open(pit_core.DATA / "weidner2013_table4.csv")):
        flags[f"W{int(r['id']):03d}"] = r["flags"]
    low = np.array(["low_error" in flags.get(r["uid"], "") for r in rows])
    for name, mask in (("low_error", sel & low),
                       ("not low_error", sel & ~low)):
        print(f"  {name:18s} n={mask.sum():2d} "
              f"Delta_M0={np.median(u0[mask]):.3f} "
              f"Delta_M0p={np.median(u1[mask]):.3f} "
              f"Delta_M1={np.median(u2[mask]):.3f} "
              f"Delta_M1w={np.median(u3[mask]):.3f}")

    print(f"\nmedian m_max ratio (observed/predicted, M_ecl>1e3): "
          f"M0 {np.median(mm[sel]/pred0[sel]):.2f}   "
          f"M1 {np.median(mm[sel]/pred1[sel]):.2f}")
    print(f"\nwrote {GATE4/'pit_circularity.csv'}")


if __name__ == "__main__":
    main()
