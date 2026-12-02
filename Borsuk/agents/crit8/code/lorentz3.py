#!/usr/bin/env python3
"""Lorentzian relaxation for C_n[K_m] with a custom set of sign-constrained block pairs.
y_u in R^{p,1}; <y_u,y_u>=1; <y_u,y_v>=0 on edges; <y_u,y_v> >= 0 on non-edges whose block pair is in PAIRS.
PAIRS: 'all', or comma list of i-j block pairs, or 'd2', 'd3', 'd2+d3:K' (all distance-2 pairs and the first K distance-3 pairs).
Usage: lorentz3.py n m p PAIRS STARTS SEED [SCALE]"""
import sys, json, numpy as np
from scipy.optimize import minimize
n, m, p, PAIRS, starts, seed = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), sys.argv[4], int(sys.argv[5]), int(sys.argv[6])
SCALE = float(sys.argv[7]) if len(sys.argv) > 7 else 1.0
N = n * m; D = p + 1
blk = np.arange(N) // m
dist = np.abs(blk[:, None] - blk[None, :]); dist = np.minimum(dist, n - dist)
A = (dist <= 1) & ~np.eye(N, dtype=bool)
d2 = [(i, (i + 2) % n) for i in range(n)]; d3 = [(i, (i + 3) % n) for i in range(n)]
if PAIRS == 'all': P = d2 + d3
elif PAIRS == 'd2': P = d2
elif PAIRS == 'd3': P = d3
elif PAIRS.startswith('d2+d3:'): P = d2 + d3[:int(PAIRS.split(':')[1])]
elif PAIRS.startswith('d3+d2:'): P = d3 + d2[:int(PAIRS.split(':')[1])]
else: P = [tuple(int(z) for z in t.split('-')) for t in PAIRS.split(',')]
SG = np.zeros((N, N), bool)
for (i, j) in P:
    SG[np.ix_(blk == i, blk == j)] = True; SG[np.ix_(blk == j, blk == i)] = True
eta = np.ones(D); eta[-1] = -1.0
rng = np.random.default_rng(seed)
def f(z):
    Y = z.reshape(N, D); G = (Y * eta) @ Y.T
    R = np.zeros((N, N))
    np.fill_diagonal(R, np.diag(G) - 1.0)
    R[A] = G[A]
    R[SG] = np.minimum(G[SG], 0.0)
    return np.sum(R * R), (4 * (R @ Y) * eta).ravel()
vals = []
for s in range(starts):
    Y0 = SCALE * rng.normal(size=(N, D)) / np.sqrt(D)
    r = minimize(f, Y0.ravel(), jac=True, method='L-BFGS-B', options={'maxiter': 40000, 'maxcor': 30, 'ftol': 1e-17, 'gtol': 1e-14})
    vals.append(r.fun)
vals = np.sort(vals)
print(json.dumps({'n': n, 'm': m, 'p': p, 'pairs': PAIRS, 'starts': starts, 'scale': SCALE, 'best': float(vals[0]), 'q': [float(v) for v in vals[:5]]}))
