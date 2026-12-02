#!/usr/bin/env python3
"""Injective realisability of windows W = {0..w-1} of Gamma19 = Cay(Z19, ±{1,2,3,5,7}) in R^d: edges (induced) at distance 1,
other pairs in [SEP, 1].  Penalty minimisation (L-BFGS), STARTS random starts.  Usage: window_real.py d SEP STARTS SEED W1 W2"""
import sys, json, numpy as np
from scipy.optimize import minimize
d, SEP, ST, seed, W1, W2 = int(sys.argv[1]), float(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5]), int(sys.argv[6])
rng = np.random.default_rng(seed)
N0 = 19; S = {1, 2, 3, 5, 7}; S |= {N0 - s for s in S}
def pen(n, E):
    P = np.array([(i, j) for i in range(n) for j in range(i + 1, n)]); Es = set(E)
    isE = np.array([(i, j) in Es for i, j in P])
    def f(z):
        X = z.reshape(n, d); Dv = X[P[:, 0]] - X[P[:, 1]]; s = (Dv * Dv).sum(1)
        r = np.where(isE, s - 1, np.maximum(s - 1, 0)); q = np.maximum(SEP * SEP - s, 0)
        val = (r * r).sum() + (q * q).sum()
        G = (4 * r - 4 * q)[:, None] * Dv; g = np.zeros_like(X); np.add.at(g, P[:, 0], G); np.add.at(g, P[:, 1], -G)
        return val, g.ravel()
    best = np.inf
    for t in range(ST):
        res = minimize(f, rng.normal(size=n * d) * rng.uniform(0.2, 0.5), jac=True, method='L-BFGS-B', options={'maxiter': 30000, 'gtol': 1e-15, 'ftol': 1e-17})
        best = min(best, res.fun)
        if best < 1e-20: break
    return best
for w in range(W1, W2 + 1):
    E = [(i, j) for i in range(w) for j in range(i + 1, w) if (j - i) % N0 in S]
    print(json.dumps({'w': w, 'edges': len(E), 'min_penalty': pen(w, E)}), flush=True)
