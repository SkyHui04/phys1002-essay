"""Which interpolation scheme matches a directly generated cloud?"""
import sys, glob
import numpy as np
sys.path[:0] = ['coding/core', 'coding/gate5']
import engine as E
from imf_param import ParamIMF, sample_cloud
from gate5_validate import direct_density, _ll_from_D

s = E.load_w13()
path = glob.glob('results/cache/bayes_nodes_n500000_a5_u26_Weid125*.npz')[0]
d = np.load(path)
D = d['D'].astype(float)
A, U = d['alpha_nodes'], d['logmup_nodes']
print('nodes', D.shape, 'alpha', A, 'logmup', U[:3], U[-2:])

ia0 = np.arange(len(s))
def wts(alpha, u):
    ia = np.clip(np.searchsorted(A, alpha) - 1, 0, len(A) - 2)
    iu = np.clip(np.searchsorted(U, u) - 1, 0, len(U) - 2)
    ta = np.clip((alpha - A[ia]) / (A[ia+1] - A[ia]), 0, 1)
    tu = np.clip((u - U[iu]) / (U[iu+1] - U[iu]), 0, 1)
    return ia, iu, ta, tu

def interp(alpha, u, mode):
    ia, iu, ta, tu = wts(alpha, u)
    out = 0.0
    for da, wa in ((0, 1-ta), (1, ta)):
        for du, wu in ((0, 1-tu), (1, tu)):
            w = wa*wu
            if mode == 'arith':
                out = out + w * D[ia+da, iu+du, ia0]
            elif mode == 'geo_alpha':
                # geometric in alpha, arithmetic in M_up
                pass
    if mode == 'geo_alpha':
        # combine the two alpha endpoints geometrically, then M_up arithmetically
        def geo(x0, x1, t):
            fl = 1e-8 * np.maximum(x0.max(axis=1, keepdims=True), x1.max(axis=1, keepdims=True))
            return np.exp((1-t)*np.log(np.maximum(x0, fl)) + t*np.log(np.maximum(x1, fl)))
        g0 = geo(D[ia, iu, ia0], D[ia+1, iu, ia0], ta)
        g1 = geo(D[ia, iu+1, ia0], D[ia+1, iu+1, ia0], ta)
        out = (1-tu)*g0 + tu*g1
    elif mode == 'geo_both':
        fl = 1e-8 * D.max(axis=(0,1))
        L = 0.0
        for da, wa in ((0, 1-ta), (1, ta)):
            for du, wu in ((0, 1-tu), (1, tu)):
                L = L + wa*wu*np.log(np.maximum(D[ia+da, iu+du, ia0], fl))
        out = np.exp(L)
    out = np.where(E.LOGM[None, :] <= u, out, 0.0)
    return out / np.maximum(out.sum(axis=1, keepdims=True), 1e-300)

for a, u in ((2.09, 1.54), (2.28, 1.80), (2.44, 2.26), (2.35, 2.176)):
    mass, mmax = sample_cloud(ParamIMF(a, 10**u), E.N_SIM, seed=E.SEED)
    ll_dir = _ll_from_D(direct_density(mass, mmax, s, s.sig_M), s, 0.10)
    line = f"({a},{u}) direct {ll_dir:8.2f} |"
    for mode in ('arith', 'geo_alpha', 'geo_both'):
        ll = _ll_from_D(interp(a, u, mode), s, 0.10)
        line += f" {mode} {ll-ll_dir:+7.3f}"
    print(line)
