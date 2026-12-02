#!/usr/bin/env python3
"""Rank-d vector colouring test: unit vectors a_u in R^d with <a_u,a_v> <= -1/d on every edge of C_n[K_m] (or other graph).
Penalty = sum_edges max(<a_u,a_v> + 1/d + MARGIN, 0)^2 (vectors normalised inside the objective).
Usage: veccol_rank.py n m d STARTS SEED [THRESH] [MARGIN]   (THRESH default 1/d)"""
import sys, json, numpy as np
from scipy.optimize import minimize
n, m, d, starts, seed = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5])
TH = float(sys.argv[6]) if len(sys.argv) > 6 else 1.0 / d
MARGIN = float(sys.argv[7]) if len(sys.argv) > 7 else 0.0
N = n * m
blk = np.arange(N) // m
dist = np.abs(blk[:, None] - blk[None, :]); dist = np.minimum(dist, n - dist)
A = (dist <= 1) & ~np.eye(N, dtype=bool)
rng = np.random.default_rng(seed)
def f(z):
    Z = z.reshape(N, d); nr = np.linalg.norm(Z, axis=1); U = Z / nr[:, None]
    G = U @ U.T
    R = np.where(A, np.maximum(G + TH + MARGIN, 0.0), 0.0)
    val = 0.5 * np.sum(R * R)
    gU = 2 * (R @ U)          # d val / dU  (each unordered pair counted twice with 0.5 -> R@U*2*0.5*2)
    gZ = (gU - np.sum(gU * U, 1)[:, None] * U) / nr[:, None]
    return val, gZ.ravel()
vals = []; best = (np.inf, None)
for s in range(starts):
    Z0 = rng.normal(size=(N, d))
    r = minimize(f, Z0.ravel(), jac=True, method='L-BFGS-B', options={'maxiter': 40000, 'maxcor': 30, 'ftol': 1e-18, 'gtol': 1e-14})
    vals.append(r.fun)
    if r.fun < best[0]: best = (r.fun, r.x)
vals = np.sort(vals)
Z = best[1].reshape(N, d); U = Z / np.linalg.norm(Z, axis=1)[:, None]; G = U @ U.T
print(json.dumps({'n': n, 'm': m, 'd': d, 'thresh': TH, 'margin': MARGIN, 'starts': starts, 'best': float(vals[0]), 'q': [float(v) for v in vals[:4]], 'max_edge_ip': float(G[A].max())}))
np.save('Borsuk/agents/crit8/out/veccol_%d_%d_d%d.npy' % (n, m, d), U)
