"""Prototype: parametric 3-segment IMF, continuity-normalised, arbitrary (alpha2, M_up).

Checks against coding/core/imf.py at (2.35, 150) and reports the sorted-sampling
m_max(M_ecl) prediction.
"""
import sys, time
from pathlib import Path
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "coding" / "core"))
import imf


class ParamIMF:
    """xi(m) = A_i m^-a_i on [b_i, b_i+1); A fixed by continuity at the breaks."""

    def __init__(self, alpha2=2.35, m_up=150.0, alpha1=0.3, alpha2_low=1.30,
                 breaks=(0.01, 0.08, 0.5)):
        self.breaks = np.array(list(breaks) + [float(m_up)])
        self.alphas = np.array([alpha1, alpha2_low, float(alpha2)])
        n = len(self.alphas)
        amp = [1.0]
        for i in range(1, n):
            amp.append(amp[-1] * self.breaks[i] ** (self.alphas[i] - self.alphas[i - 1]))
        self.amp = np.array(amp)
        num = np.array([self.amp[i] * self._I(self.breaks[i], self.breaks[i + 1],
                                               self.alphas[i], 0) for i in range(n)])
        mas = np.array([self.amp[i] * self._I(self.breaks[i], self.breaks[i + 1],
                                               self.alphas[i], 1) for i in range(n)])
        self.num, self.mas = num, mas
        self.cum = np.concatenate(([0.0], np.cumsum(num) / num.sum()))
        self.mean = float(mas.sum() / num.sum())

    @staticmethod
    def _I(a, b, al, power):
        p = power - al
        if abs(p + 1.0) < 1e-12:
            return np.log(b / a)
        return (b ** (p + 1) - a ** (p + 1)) / (p + 1)

    def cdf(self, m):
        m = np.atleast_1d(np.asarray(m, float))
        out = np.zeros_like(m)
        for i in range(len(self.alphas)):
            a, b = self.breaks[i], self.breaks[i + 1]
            mc = np.clip(m, a, b)
            frac = self.amp[i] * self._I(a, mc, self.alphas[i], 0) / self.num[i]
            out = np.where(m >= b, self.cum[i + 1],
                           np.where(m > a, self.cum[i] + frac * (self.cum[i + 1] - self.cum[i]), out))
        return np.clip(out, 0.0, 1.0)

    def ppf(self, p):
        p = np.atleast_1d(np.asarray(p, float))
        out = np.full_like(p, np.nan)
        for i in range(len(self.alphas)):
            lo, hi = self.cum[i], self.cum[i + 1]
            sel = (p > lo) & (p <= hi)
            if not np.any(sel):
                continue
            a, b, al = self.breaks[i], self.breaks[i + 1], self.alphas[i]
            u = (p[sel] - lo) / (hi - lo) * self.num[i] / self.amp[i]
            if abs(1.0 - al) < 1e-12:
                val = a * np.exp(u)
            else:
                val = (a ** (1 - al) + u * (1 - al)) ** (1 / (1 - al))
            out[sel] = np.clip(val, a, b)
        return out

    def survival(self, m):
        return 1.0 - self.cdf(m)

    def sorted_mmax(self, m_ecl, n_grid=800):
        """m_max s.t. N_stars * P(>m) = 1, capped at m_up (sorted sampling)."""
        n = np.atleast_1d(np.asarray(m_ecl, float)) / self.mean
        target = 1.0 / n
        # P(>m), monotone decreasing, solve directly by interpolation in log m
        m = np.exp(np.linspace(np.log(self.breaks[0] * 1.0001), np.log(self.breaks[-1]), n_grid))
        s = self.survival(m)
        out = np.empty_like(n)
        for i, t in enumerate(target):
            if t >= s[0]:
                out[i] = self.breaks[0]
            elif t <= s[-1]:
                out[i] = self.breaks[-1]
            else:
                # survival decreasing in m; interp in log m
                out[i] = np.exp(np.interp(np.log(t), np.log(s[::-1]), np.log(m[::-1])))
        return out


if __name__ == "__main__":
    p = ParamIMF(2.35, 150.0)
    imf.configure("kroupa2002")
    m = np.array([0.005, 0.02, 0.1, 0.4, 0.5, 1.0, 10.0, 100.0, 149.0])
    print("mean", p.mean, imf.mean_mass())
    print("cdf  err", np.max(np.abs(p.cdf(m) - imf.cdf(m))))
    print("ppf  err", np.max(np.abs(p.ppf(p.cdf(m)) - m) / m))
    print("N(1e3)", 1000 / p.mean)
    for mm in (10, 100, 1000, 1e4):
        q = imf.mmax_quantiles(mm)
        print(f"M={mm:7.0f}  random median={q[0.5][0]:6.1f}  1/6={q[1/6][0]:6.1f}  "
              f"sorted={p.sorted_mmax(mm)[0]:6.1f}")
    # sensitivity to alpha, m_up
    print("\nalpha sweep at M=1e3 (random median, sorted):")
    for a in (2.05, 2.2, 2.35, 2.5, 2.65):
        q = ParamIMF(a, 150.0)
        print(f"  a={a}: <m>={q.mean:.3f} sorted={q.sorted_mmax(1e3)[0]:5.1f}")
    print("\nm_up sweep at M=1e3 (sorted, mean):")
    for u in (50, 80, 100, 150, 200, 300):
        q = ParamIMF(2.35, u)
        print(f"  m_up={u}: <m>={q.mean:.3f} sorted={q.sorted_mmax(1e3)[0]:5.1f}")
