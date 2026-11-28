"""Prototype 2: binned conditional density + per-cluster kernels vs KernelCDF.

Goal: prove the likelihood engine can reproduce the accepted PIT (median u 0.2351,
Delta 0.0792) before any fitting code is written.
"""
import sys
from pathlib import Path
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "coding" / "core"))
sys.path.insert(0, str(ROOT / "temp"))
import pit_core
from proto_imf import ParamIMF
from proto_engine import sample_cloud


def load_cols():
    rows, mecl, mmax, low = pit_core.load_primary()
    sig_m, sig_M = [], []
    keep = []
    for k, r in enumerate(rows):
        mx = float(r["m_max"])
        lo = pit_core.float_or_nan(r["m_max_err_lo"])
        hi = pit_core.float_or_nan(r["m_max_err_hi"])
        if not (np.isfinite(lo) or np.isfinite(hi)):
            continue                      # no per-cluster m_max error -> not in the fit
        keep.append(k)
        s = 0.5 * (np.nan_to_num(lo) + np.nan_to_num(hi)) / mx / np.log(10.0)
        sig_m.append(max(s, 0.02))
        M = float(r["M_ecl"])
        lo = pit_core.float_or_nan(r["M_ecl_err_lo"])
        hi = pit_core.float_or_nan(r["M_ecl_err_hi"])
        sig_M.append(max(np.log10(1 + 0.5 * (np.nan_to_num(lo) + np.nan_to_num(hi)) / M), 0.02))
    keep = np.array(keep)
    return np.array(mecl)[keep], np.array(mmax)[keep], np.array(sig_m), np.array(sig_M)


class Engine:
    def __init__(self, mass, mmax, nm=240, nlm=160, logM=(0.2, 6.2), logm=(-1.1, 2.6)):
        self.lMe = np.linspace(*logM, nm + 1)
        self.lme = np.linspace(*logm, nlm + 1)
        self.lM = 0.5 * (self.lMe[1:] + self.lMe[:-1])
        self.lm = 0.5 * (self.lme[1:] + self.lme[:-1])
        self.hist, _, _ = np.histogram2d(np.log10(mass), np.log10(mmax),
                                         bins=(self.lMe, self.lme))
        self.dm = np.diff(self.lme)[0]

    def cond(self, logM_obs, sig_M):
        """Rows: p(logm | M_obs), normalised, (nclus, nlm); KM kept."""
        KM = np.exp(-0.5 * ((self.lM[None, :] - np.asarray(logM_obs)[:, None])
                            / np.asarray(sig_M)[:, None]) ** 2)
        pM = KM @ self.hist
        return pM / np.maximum(pM.sum(axis=1, keepdims=True), 1e-300), KM

    def u(self, logM_obs, sig_M, logm_obs, sig_m, cond=None):
        if cond is None:
            cond, KM = self.cond(logM_obs, sig_M)
        # cumulative over logm, mid-bin convention, then interpolate per row
        cdf = np.cumsum(cond, axis=1) - 0.5 * cond
        out = np.empty(len(logM_obs))
        idx = np.clip(np.searchsorted(self.lm, logm_obs) - 1, 0, len(self.lm) - 2)
        for k in range(len(logM_obs)):
            y0, y1 = cdf[k, idx[k]], cdf[k, idx[k] + 1]
            x0, x1 = self.lm[idx[k]], self.lm[idx[k] + 1]
            w = np.clip((logm_obs[k] - x0) / (x1 - x0), 0, 1)
            out[k] = y0 + w * (y1 - y0)
        return np.clip(out, 0, 1)


if __name__ == "__main__":
    mass, mmax = sample_cloud(ParamIMF(2.35, 150.0), 500_000)
    mecl, mo, sig_m, sig_M = load_cols()
    logM, logm = np.log10(mecl), np.log10(mo)
    F = pit_core.KernelCDF(mass, mmax)
    u0 = F(mecl, mo)
    print("KernelCDF: median u", round(float(np.median(u0)), 4),
          "Delta", round(float(np.median(u0[mecl > 1e3])), 4))

    eng = Engine(mass, mmax)
    for name, sM in [("fixed 0.249", np.full(len(mecl), 0.249)),
                     ("per-cluster", sig_M)]:
        u = eng.u(logM, sM, logm, sig_m)
        print(f"{name:12s}: median u {np.median(u):.4f}  Delta {np.median(u[mecl>1e3]):.4f}"
              f"  max|du| {np.max(np.abs(u-u0)):.4f}  corr {np.corrcoef(u,u0)[0,1]:.5f}")
    # KS on the per-cluster version
    from scipy import stats
    u = eng.u(logM, sig_M, logm, sig_m)
    print("KS per-cluster:", stats.kstest(u, "uniform"))
    print("sanity: rows sum to 1 ->", eng.cond(logM, sig_M)[0].sum(axis=1)[:3])
