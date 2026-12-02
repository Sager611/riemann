#!/usr/bin/env python3
"""cex4: best simplex fan on a finite set (open3b's Lemma CF: cells = argmax <x - c, Q v_i>, v_i a regular simplex, apex c,
rotation Q in SO(4)).  value(X) = min over fans of the max cell diameter.  Random fans + Nelder-Mead from the best few.
Usage: fan_eval.py SET.npy [NRAND] [NNM] [SEED]"""
import sys, numpy as np
from scipy.optimize import minimize
from scipy.linalg import expm
X = np.load(sys.argv[1]); NR = int(sys.argv[2]) if len(sys.argv) > 2 else 3000; NNM = int(sys.argv[3]) if len(sys.argv) > 3 else 12
rng = np.random.default_rng(int(sys.argv[4]) if len(sys.argv) > 4 else 0)
E5 = np.eye(5) - 0.2; U, S_, Vt = np.linalg.svd(E5); V5 = U[:, :4] * S_[:4]; V5 /= np.linalg.norm(V5, axis=1, keepdims=True)
iu = np.triu_indices(4, 1)
def mat(p): A = np.zeros((4, 4)); A[iu] = p[:6]; A = A - A.T; return expm(A)
n2 = (X * X).sum(1); D = np.sqrt(np.maximum(n2[:, None] + n2[None] - 2 * X @ X.T, 0))
def worst(p):
    cl = np.argmax((X - p[6:10]) @ (V5 @ mat(p).T).T, 1); w = 0.0
    for k in range(5):
        I = np.flatnonzero(cl == k)
        if len(I) > 1: w = max(w, D[np.ix_(I, I)].max())
    return w
cand = [np.r_[rng.normal(size=6) * 2, rng.normal(size=4) * 0.15] for _ in range(NR)]
vals = np.array([worst(p) for p in cand]); order = np.argsort(vals)
best = vals[order[0]]
for k in order[:NNM]:
    res = minimize(worst, cand[k], method='Nelder-Mead', options={'maxiter': 3000, 'xatol': 1e-6, 'fatol': 1e-7})
    best = min(best, res.fun)
print('%s N=%d best_fan=%.4f random_best=%.4f' % (sys.argv[1].split('/')[-1], len(X), best, vals[order[0]]))
