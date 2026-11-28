"""Prototype 3: node grid + interpolation + coarse likelihood scan for H0/H1.

Purpose: confirm the likelihood is smooth, find roughly where the MAP is, and
estimate dynesty runtime. Nothing here is a result.
"""
import sys, time
from pathlib import Path
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "coding" / "core"))
sys.path.insert(0, str(ROOT / "temp"))
import pit_core
from proto_imf import ParamIMF
from proto_engine import sample_cloud
from proto_engine2 import Engine, load_cols

ALPHA = np.array([2.15, 2.35, 2.55])
MU = np.array([40.0, 80.0, 150.0, 250.0])


def build_nodes(n=400_000, seed=20261110):
    t0 = time.time()
    nodes = np.empty((len(ALPHA), len(MU), 125, 160))
    for i, a in enumerate(ALPHA):
        for j, u in enumerate(MU):
            mass, mmax = sample_cloud(ParamIMF(a, u), n, seed=seed)
            nodes[i, j] = Engine(mass, mmax).cond(logM, sig_M)[0]
    print(f"nodes built in {time.time()-t0:.1f}s")
    return nodes


def logD(nodes, alpha, mu):
    """Bilinear (log-linear) interpolation of the node densities, renormalised."""
    ia = np.clip(np.searchsorted(ALPHA, alpha) - 1, 0, len(ALPHA) - 2)
    iu = np.clip(np.searchsorted(MU, mu) - 1, 0, len(MU) - 2)
    ta = np.clip((alpha - ALPHA[ia]) / (ALPHA[ia + 1] - ALPHA[ia]), 0, 1)
    tu = np.clip((mu - MU[iu]) / (MU[iu + 1] - MU[iu]), 0, 1)
    w = {(0, 0): (1 - ta) * (1 - tu), (1, 0): ta * (1 - tu),
         (0, 1): (1 - ta) * tu, (1, 1): ta * tu}
    L = np.zeros_like(nodes[0, 0])
    for (da, du), wt in w.items():
        L += wt * np.log(nodes[ia + da, iu + du] + 1e-300)
    D = np.exp(L)
    return D / D.sum(axis=1, keepdims=True)


if __name__ == "__main__":
    mecl, mo, sig_m, sig_M = load_cols()
    logM, logm = np.log10(mecl), np.log10(mo)
    lm_grid = 0.5 * (np.linspace(-1.1, 2.6, 161)[1:] + np.linspace(-1.1, 2.6, 161)[:-1])

    NODES = build_nodes(400_000)

    def loglike(alpha, mu, sig_int, data=True):
        D = logD(NODES, alpha, mu)
        stot = np.sqrt(sig_m ** 2 + sig_int ** 2)
        K = np.exp(-0.5 * ((lm_grid[None, :] - logm[:, None]) / stot[:, None]) ** 2)
        p = np.sum(D * K, axis=1)
        return float(np.sum(np.log(np.maximum(p, 1e-300))))

    # H1: deterministic sorted sampling + M-error marginalisation
    gh_x, gh_w = np.polynomial.hermite_e.hermegauss(24)
    gh_w = gh_w / gh_w.sum()

    def loglike_H1(alpha, mu, sig_int):
        p = ParamIMF(alpha, mu)
        stot = np.sqrt(sig_m ** 2 + sig_int ** 2)
        ll = 0.0
        for i in range(len(mecl)):
            Mt = logM[i] + sig_M[i] * gh_x
            ms = np.log10(p.sorted_mmax(10 ** Mt))
            dens = np.sum(gh_w * np.exp(-0.5 * ((logm[i] - ms) / stot[i]) ** 2))
            ll += np.log(max(dens / (stot[i] * np.sqrt(2 * np.pi)), 1e-300))
        return float(ll)

    print("\nH0 scan (sigma_int=0):")
    best = (-np.inf, None)
    for a in (2.15, 2.25, 2.35, 2.45, 2.55):
        row = []
        for u in (40, 60, 80, 120, 150, 250):
            ll = loglike(a, u, 0.0)
            row.append(f"{ll:8.1f}")
            if ll > best[0]:
                best = (ll, (a, u))
        print(f"  a={a}: " + " ".join(row))
    print("  best grid point", best)

    print("\nsigma_int at the best point:")
    a, u = best[1]
    for s in (0.0, 0.05, 0.1, 0.15, 0.2, 0.3, 0.4):
        print(f"   s={s}: {loglike(a,u,s):9.2f}")

    print("\nH1 scan (sigma_int=0):")
    for a in (2.15, 2.35, 2.55, 2.65):
        print(f"  a={a}: " + " ".join(f"{loglike_H1(a,u,0.0):8.1f}"
                                      for u in (40, 80, 150, 250)))

    # timing
    t0 = time.time()
    for _ in range(200):
        loglike(2.35, 150, 0.1)
    print(f"\nH0 eval: {(time.time()-t0)/200*1e3:.3f} ms")
