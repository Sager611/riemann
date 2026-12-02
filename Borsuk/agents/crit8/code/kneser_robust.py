#!/usr/bin/env python3
"""Robust Kneser threshold: minimise max_i ||P_i P_{i+1}|| (cosine of the smallest principal angle between consecutive
subspaces) over 7-cycles of m-dim subspaces Y_i of R^D.  Smooth surrogate: minimise sum_i ||P_i P_{i+1}||_F^(2p) with growing p,
report max_i ||P_i P_{i+1}|| (spectral) and sum of squared cosines.  Usage: kneser_robust.py n m D STARTS SEED"""
import sys, json, numpy as np
from scipy.optimize import minimize
n, m, D, starts, seed = map(int, sys.argv[1:6])
rng = np.random.default_rng(seed)
def frames(z):
    Q = []
    for i in range(n):
        A = z[i * D * m:(i + 1) * D * m].reshape(D, m)
        q, _ = np.linalg.qr(A); Q.append(q)
    return Q
def obj(z, p):
    Q = frames(z); tot = 0.0
    for i in range(n):
        Mx = Q[i].T @ Q[(i + 1) % n]
        tot += np.sum(Mx ** 2) ** p
    return tot
best = None
for s in range(starts):
    z = rng.normal(size=n * D * m)
    for p in (1, 2, 4, 8):
        r = minimize(obj, z, args=(p,), method='L-BFGS-B', options={'maxiter': 5000})
        z = r.x
    Q = frames(z)
    spec = [np.linalg.norm(Q[i].T @ Q[(i + 1) % n], 2) for i in range(n)]
    fro = [np.sum((Q[i].T @ Q[(i + 1) % n]) ** 2) for i in range(n)]
    val = max(spec)
    if best is None or val < best[0]: best = (val, spec, fro)
print(json.dumps({'n': n, 'm': m, 'D': D, 'starts': starts, 'min_max_cos': best[0], 'cos': [round(x, 4) for x in best[1]], 'fro2': [round(x, 4) for x in best[2]]}))
