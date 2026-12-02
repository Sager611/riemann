#!/usr/bin/env python3
"""Greedy minimal non-injectively-realisable induced subgraph of a given vertex set of Gamma19 in R^5.
pen(W) = min over STARTS of the penalty with separation SEP; 'non-realisable' iff pen > THR.
Usage: g19_core.py SEP STARTS THR SEED v1,v2,... [N S(comma) d]"""
import sys, json, numpy as np
from scipy.optimize import minimize
SEP, ST, THR, seed = float(sys.argv[1]), int(sys.argv[2]), float(sys.argv[3]), int(sys.argv[4])
W0 = [int(v) for v in sys.argv[5].split(',')]
rng = np.random.default_rng(seed); d = 5
N0 = 19; S = {1, 2, 3, 5, 7}
if len(sys.argv) > 8:
    N0 = int(sys.argv[6]); S = {int(s) for s in sys.argv[7].split(',')}; d = int(sys.argv[8])
S |= {N0 - s for s in S}
def pen(W):
    n = len(W); P = np.array([(i, j) for i in range(n) for j in range(i + 1, n)])
    isE = np.array([((W[j] - W[i]) % N0) in S for i, j in P])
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
        if best < THR * 1e-3: break
    return best
cur = list(W0); p0 = pen(cur)
print(json.dumps({'start': cur, 'pen': p0}), flush=True)
changed = True
while changed:
    changed = False
    for v in list(cur):
        trial = [u for u in cur if u != v]
        pv = pen(trial)
        if pv > THR:
            cur = trial; changed = True
            print(json.dumps({'removed': v, 'size': len(cur), 'pen': pv}), flush=True)
print(json.dumps({'core': cur, 'size': len(cur), 'pen': pen(cur)}), flush=True)
