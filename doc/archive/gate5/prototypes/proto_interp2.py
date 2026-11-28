"""Interpolation in alpha: linear vs quadratic, density vs log-density."""
import sys, glob
import numpy as np
sys.path[:0] = ['coding/core', 'coding/gate5']
import engine as E
from imf_param import ParamIMF, sample_cloud
from gate5_validate import direct_density, _ll_from_D

s = E.load_w13()
d = np.load(glob.glob('results/cache/bayes_nodes_n500000_a5_u26_Weid125*.npz')[0])
D = d['D'].astype(float); A, U = d['alpha_nodes'], d['logmup_nodes']
idx = np.arange(len(s))


def axis(nodes, x):
    if len(nodes) == 1:
        return 0, 0.0
    i = int(np.clip(np.searchsorted(nodes, x) - 1, 0, len(nodes) - 2))
    return i, float(np.clip((x - nodes[i]) / (nodes[i + 1] - nodes[i]), 0, 1))


def lagrange3(x, xs):
    w = []
    for i in range(3):
        wi = 1.0
        for j in range(3):
            if j != i:
                wi *= (x - xs[j]) / (xs[i] - xs[j])
        w.append(wi)
    return w


def interp(alpha, u, mode):
    iu, tu = axis(U, u)
    Dm = D[:, iu, idx] * (1 - tu) + D[:, np.minimum(iu + 1, len(U) - 1), idx] * tu
    Dp = D[:, np.minimum(iu + 1, len(U) - 1), idx] * (1 - tu) + D[:, iu, idx] * tu
    # Dm: alpha-node rows at this u, shape (5, n, nlm)
    if mode == 'lin':
        i, t = axis(A, alpha)
        out = (1 - t) * Dm[i] + t * Dm[np.minimum(i + 1, len(A) - 1)]
    elif mode == 'quad':
        i = int(np.clip(np.searchsorted(A, alpha) - 1, 0, len(A) - 3))
        i = min(i, len(A) - 3)
        w = lagrange3(alpha, A[i:i + 3])
        out = sum(wi * Dm[i + k] for k, wi in enumerate(w))
        out = np.maximum(out, 0)
    elif mode == 'loglin':
        i, t = axis(A, alpha)
        fl = 1e-10 * Dm.max(axis=(0, 1))
        out = np.exp((1 - t) * np.log(np.maximum(Dm[i], fl))
                     + t * np.log(np.maximum(Dm[min(i + 1, len(A) - 1)], fl)))
    elif mode == 'logquad':
        i = min(int(np.clip(np.searchsorted(A, alpha) - 1, 0, len(A) - 3)), len(A) - 3)
        w = lagrange3(alpha, A[i:i + 3])
        fl = 1e-10 * Dm.max(axis=(0, 1))
        L = sum(wi * np.log(np.maximum(Dm[i + k], fl)) for k, wi in enumerate(w))
        out = np.exp(L)
    out = np.where(E.LOGM[None, :] <= u, out, 0.0)
    return out / np.maximum(out.sum(axis=1, keepdims=True), 1e-300)


for a, u in ((2.20, 2.10), (2.48, 1.85), (2.30, 2.00), (2.44, 2.26), (2.60, 1.95)):
    mass, mmax = sample_cloud(ParamIMF(a, 10 ** u), E.N_SIM, seed=E.SEED)
    ll_dir = _ll_from_D(direct_density(mass, mmax, s, s.sig_M), s, 0.10)
    line = f"({a},{u}) direct {ll_dir:7.2f} |"
    for mode in ('lin', 'quad', 'loglin', 'logquad'):
        line += f" {mode} {_ll_from_D(interp(a,u,mode), s, 0.10)-ll_dir:+7.3f}"
    print(line)
