#!/usr/bin/env python3
"""Greedy vertex-minimal core of P17 (or any circulant) for the rank-d strict vector colouring with threshold thr.
Usage: vecol_core.py N S(comma) d thr STARTS THR SEED"""
import sys, json, numpy as np
from scipy.optimize import minimize
N, S, d, thr, ST, TH, seed = int(sys.argv[1]), [int(s) for s in sys.argv[2].split(',')], int(sys.argv[3]), float(sys.argv[4]), int(sys.argv[5]), float(sys.argv[6]), int(sys.argv[7])
rng = np.random.default_rng(seed)
SS = set(S) | {N - s for s in S}
def pen(W):
    n = len(W); E = np.array([(a, b) for a in range(n) for b in range(a + 1, n) if (W[b] - W[a]) % N in SS])
    if len(E) == 0: return 0.0
    def f(z):
        X = z.reshape(n, d); nr = np.linalg.norm(X, axis=1); U = X / nr[:, None]
        g_ = (U[E[:, 0]] * U[E[:, 1]]).sum(1) - thr; r = np.maximum(g_, 0)
        val = (r * r).sum()
        GU = np.zeros_like(U); np.add.at(GU, E[:, 0], (2 * r)[:, None] * U[E[:, 1]]); np.add.at(GU, E[:, 1], (2 * r)[:, None] * U[E[:, 0]])
        GX = (GU - (GU * U).sum(1)[:, None] * U) / nr[:, None]
        return val, GX.ravel()
    best = np.inf
    for t in range(ST):
        r = minimize(f, rng.normal(size=n * d), jac=True, method='L-BFGS-B', options={'maxiter': 20000, 'gtol': 1e-15, 'ftol': 1e-17})
        best = min(best, r.fun)
        if best < TH * 1e-3: break
    return best
cur = list(range(N)); print(json.dumps({'start': len(cur), 'pen': pen(cur)}), flush=True)
changed = True
while changed:
    changed = False
    for v in list(cur):
        trial = [u for u in cur if u != v]
        p = pen(trial)
        if p > TH:
            cur = trial; changed = True; print(json.dumps({'removed': v, 'size': len(cur), 'pen': p}), flush=True)
print(json.dumps({'core': cur, 'size': len(cur), 'pen': pen(cur)}), flush=True)
