#!/usr/bin/env python3
"""
Gate 4, step 5: calibration of the published statistic and of the correction.

Two different nulls matter, and they answer different questions.

null_published
    Under H0 (the cloud is the truth) *and* the W13 estimator (M_ecl is derived
    from a census), what is the sampling distribution of the **published**
    statistic, Delta = median(u | M_ecl > 1e3)?  If that null sits at 0.5 the
    accepted test was already calibrated. If it sits well below 0.5, part of the
    published deficit is manufactured by conditioning on a derived mass.

null_corrected
    Same generated data, but analysed with M1 (condition on M_inf, the same
    variable the observer conditioned on). This must be uniform, median 0.5; it
    is a check that the M1 implementation is unbiased, not a result.

Method. For cluster i the census defines a weighted sample of m_max (weights =
kernel in the conditioning variable). Its quantiles are exactly the m_max
values H0 + estimator would produce for that cluster. Evaluating the *published*
kernel at those quantiles gives the per-cluster distribution of u_base;
evaluating the *M1* kernel gives the distribution of u_corr. One quantile per
cluster, median over the 55 high-mass clusters, is one replicate of Delta.

The bandwidth used to draw a quantile and the bandwidth used to evaluate it are
kept identical within a model: mixing them (an earlier bug) biases the
corrected null low by ~0.05.

Outputs
-------
results/gate4/recovery.csv
results/gate4/recovery_null.npz
"""

from __future__ import annotations

import csv
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import _paths  # noqa: F401,E402

import numpy as np

import estimator as E
import gate4_cloud
import imf
import pit_core

GATE4 = pit_core.RESULTS / "gate4"
HI = 1e3
NQ = 40                 # quantile grid per cluster
REPL = 40000
INJECT = 0.46           # observed median m_max ratio at M_ecl > 1e3


def weighted_quantiles(values, weights, qs):
    o = np.argsort(values)
    v = np.asarray(values, float)[o]
    w = np.asarray(weights, float)[o]
    c = np.cumsum(w)
    c /= c[-1]
    return np.interp(qs, c, v)


def kernel_cdf(log_mass, mmax, log_m, m_max, bw):
    """G_i at every injected m_max; vectorised over m_max."""
    w = np.exp(-0.5 * ((log_mass - log_m) / bw) ** 2)
    o = np.argsort(mmax)
    wc = np.cumsum(w[o])
    mm = np.asarray(mmax, float)[o]
    return np.interp(np.log10(m_max), np.log10(mm), wc / w.sum(),
                     left=0.0, right=1.0)


def main():
    GATE4.mkdir(parents=True, exist_ok=True)
    rows = E.assign(imf.DEFAULT)
    mass, mmax, counts, th, mabove, mth = gate4_cloud.get(imf.DEFAULT)
    imf.configure(imf.DEFAULT)

    m = np.array([r["M_ecl"] for r in rows])
    sig = np.array([r["sigma_logM"] for r in rows])
    log_true = np.log10(np.maximum(mass, 1e-30))
    from gate4_pit import cdf_fixed_bw, delta, model_masses
    log_minf = model_masses(rows, counts, th, mabove, mth)

    qs = (np.arange(NQ) + 0.5) / NQ
    # per-cluster PIT values at the NQ H0 quantiles
    u_pub = np.full((len(rows), NQ), np.nan)   # published statistic (M0)
    u_het = np.full((len(rows), NQ), np.nan)   # M0' heteroscedastic
    u_cor = np.full((len(rows), NQ), np.nan)   # M1, matching bandwidth
    u_inj = np.full((len(rows), NQ), np.nan)   # published, injected m_max

    for i, r in enumerate(rows):
        if r["branch"] == "estimator":
            lm = log_minf[i]
            ok = np.isfinite(lm)
            cv, mv = lm[ok], mmax[ok]
        else:
            cv, mv = log_true, mmax

        # draw the m_max quantiles under the estimator's own conditioning and
        # bandwidth (this is what M1 assumes the data look like under H0)
        w = np.exp(-0.5 * ((cv - np.log10(m[i])) / sig[i]) ** 2)
        mq = weighted_quantiles(mv, w, qs)

        u_pub[i] = kernel_cdf(log_true, mmax, np.log10(m[i]), mq,
                              pit_core.DEFAULT_BW)
        u_het[i] = kernel_cdf(log_true, mmax, np.log10(m[i]), mq, sig[i])
        if r["branch"] == "estimator":
            u_cor[i] = kernel_cdf(cv, mv, np.log10(m[i]), mq, sig[i])
        else:
            u_cor[i] = u_pub[i]
        u_inj[i] = kernel_cdf(log_true, mmax, np.log10(m[i]),
                              mq * INJECT, pit_core.DEFAULT_BW)

    sel = np.where(m > HI)[0]
    rng = np.random.default_rng(20261124)
    idx = rng.integers(0, NQ, size=(REPL, sel.size))

    def delta_dist(x):
        return np.median(x[sel[None, :], idx], axis=1)

    d_pub = delta_dist(u_pub)
    d_het = delta_dist(u_het)
    d_cor = delta_dist(u_cor)
    d_inj = delta_dist(u_inj)

    obs_base = delta(np.array([cdf_fixed_bw(log_true, mmax, np.log10(m[i]),
                                            rows[i]["m_max"],
                                            pit_core.DEFAULT_BW)
                               for i in range(len(rows))]), m)
    from gate4_pit import cdf_het, estimator_pit
    mm_obs = np.array([r["m_max"] for r in rows])
    u_m1 = estimator_pit(rows, log_minf, mmax, mm_obs, m, sig)
    u_m1_lit = np.array([cdf_het(log_true, mmax, np.log10(m[i]), mm_obs[i], sig[i])
                         for i in range(len(rows))])
    bad = ~np.isfinite(u_m1)
    u_m1[bad] = u_m1_lit[bad]
    obs_corr = delta(u_m1, m)

    p_pub = float(np.mean(d_pub <= obs_base))
    p_cor = float(np.mean(d_cor <= obs_corr))

    out = []
    for name, d in (("null_published", d_pub),
                    ("null_published_het", d_het),
                    ("null_corrected", d_cor),
                    ("injected_0.46", d_inj)):
        out.append(dict(case=name, n=sel.size, repl=REPL,
                        p5=round(float(np.percentile(d, 5)), 4),
                        p50=round(float(np.percentile(d, 50)), 4),
                        p95=round(float(np.percentile(d, 95)), 4),
                        mean=round(float(d.mean()), 4),
                        sd=round(float(d.std()), 4)))
    out.append(dict(case="observed_published", n=sel.size, repl=1,
                    p5=round(obs_base, 4), p50=round(obs_base, 4),
                    p95=round(obs_base, 4), mean=round(obs_base, 4), sd=0.0))
    out.append(dict(case="observed_corrected", n=sel.size, repl=1,
                    p5=round(obs_corr, 4), p50=round(obs_corr, 4),
                    p95=round(obs_corr, 4), mean=round(obs_corr, 4), sd=0.0))

    with open(GATE4 / "recovery.csv", "w", newline="") as f:
        wr = csv.DictWriter(f, fieldnames=["case", "n", "repl", "p5", "p50",
                                           "p95", "mean", "sd"])
        wr.writeheader()
        wr.writerows(out)

    np.savez_compressed(GATE4 / "recovery_null.npz",
                        null_published=d_pub,
                        null_published_het=d_het,
                        null_corrected=d_cor,
                        injected=d_inj,
                        observed_published=obs_base,
                        observed_corrected=obs_corr)

    power = float(np.mean(d_inj <= np.percentile(d_pub, 5)))

    print(f"{'case':22s} {'5%':>7s} {'50%':>7s} {'95%':>7s} {'sd':>6s}")
    for o in out:
        print(f"{o['case']:22s} {o['p5']:7.3f} {o['p50']:7.3f} {o['p95']:7.3f} "
              f"{o['sd']:6.3f}")
    print(f"\nP(published null <= observed {obs_base:.3f}) = {p_pub:.5f}")
    print(f"P(corrected null <= observed {obs_corr:.3f}) = {p_cor:.5f}")
    print(f"power of the published test at 5% (m_max x {INJECT}): {power:.2f}")
    print(f"wrote {GATE4/'recovery.csv'}")


if __name__ == "__main__":
    main()
