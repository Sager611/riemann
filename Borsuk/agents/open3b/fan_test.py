"""fan_test.py - best simplex fan (apex c, rotation Q) per instance (open3b): max monochromatic distance."""
import sys, glob; sys.path.insert(0, 'Borsuk/agents/open3b')
import numpy as np, c3b
from scipy.optimize import minimize
from scipy.spatial.transform import Rotation
rng = np.random.default_rng(0)
# regular simplex in R^4 (5 unit vectors, pairwise <,> = -1/4)
E = np.eye(5) - 0.2; U, S, Vt = np.linalg.svd(E); V5 = U[:, :4] * S[:4]; V5 /= np.linalg.norm(V5, axis=1, keepdims=True)
def rot4(params):
    A = np.zeros((4, 4)); iu = np.triu_indices(4, 1); A[iu] = params[:6]; A = A - A.T
    from scipy.linalg import expm
    return expm(A)
def worst(X, D, params):
    Q = rot4(params[:6]); c = params[6:10]
    cl = np.argmax((X - c) @ (V5 @ Q.T).T, 1)
    w = 0.0
    for k in range(5):
        I = np.flatnonzero(cl == k)
        if len(I) > 1: w = max(w, D[np.ix_(I, I)].max())
    return w
sets = [('cex435', c3b.load_q3('Borsuk/agents/open3/cex_points.txt'))] + [(f.split('/')[-1], np.load(f)) for f in sorted(glob.glob('Borsuk/agents/cex4/aws/dc_*_Y.npy'))] + [(f.split('/')[-1], np.load(f)) for f in sorted(glob.glob('Borsuk/agents/open3b/out/anneal_*.npy')) + sorted(glob.glob('Borsuk/agents/open3b/out/rjadv_*.npy'))]
for name, X in sets:
    D = np.sqrt(c3b.dist2(X))
    best = (9, None)
    for it in range(1500):
        pr = np.r_[rng.normal(size=6) * 2, rng.normal(size=4) * 0.15]
        w = worst(X, D, pr)
        if w < best[0]: best = (w, pr)
    res = minimize(lambda p: worst(X, D, p), best[1], method='Nelder-Mead', options={'maxiter': 3000})
    w = min(best[0], res.fun)
    t, _ = c3b.max_margin(X, 0.6, 1.0, 11)
    print(f'{name} n={len(X)} best fan {w:.4f}  optimal t* {t:.4f}', flush=True)

