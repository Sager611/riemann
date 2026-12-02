#!/usr/bin/env python3
"""Rank-d vector colouring test for a circulant Cay(Z_N, +-S) or C_n[K_m] ('lex:n:m'): unit vectors in R^d with
<a_u,a_v> <= -TH on every edge (TH = 1/d default).  Penalty = sum_edges max(<a_u,a_v> + TH, 0)^2.
Usage: veccol_any.py GRAPH d STARTS SEED [TH]   GRAPH = circ:N:s1,s2,.. | lex:n:m | paley:q"""
import sys, json, numpy as np
from scipy.optimize import minimize
from fractions import Fraction
spec, d, starts, seed = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4])
TH = float(Fraction(sys.argv[5])) if len(sys.argv) > 5 else 1.0 / d
t = spec.split(':')
if t[0] == 'lex':
    n, m = int(t[1]), int(t[2]); N = n * m; blk = np.arange(N) // m
    dist = np.abs(blk[:, None] - blk[None, :]); dist = np.minimum(dist, n - dist)
    A = (dist <= 1) & ~np.eye(N, dtype=bool)
else:
    if t[0] == 'paley':
        N = int(t[1]); Sset = {(x * x) % N for x in range(1, N)}
    else:
        N = int(t[1]); Sset = {int(s) % N for s in t[2].split(',')}; Sset |= {(-s) % N for s in Sset}
    A = np.zeros((N, N), bool)
    for u in range(N):
        for v in range(N):
            if u != v and (v - u) % N in Sset: A[u, v] = True
rng = np.random.default_rng(seed)
def f(z):
    Z = z.reshape(N, d); nr = np.linalg.norm(Z, axis=1); U = Z / nr[:, None]
    G = U @ U.T
    R = np.where(A, np.maximum(G + TH, 0.0), 0.0)
    gU = 2 * (R @ U)
    gZ = (gU - np.sum(gU * U, 1)[:, None] * U) / nr[:, None]
    return 0.5 * np.sum(R * R), gZ.ravel()
vals = []
for s in range(starts):
    r = minimize(f, rng.normal(size=(N, d)).ravel(), jac=True, method='L-BFGS-B', options={'maxiter': 40000, 'maxcor': 30, 'ftol': 1e-18, 'gtol': 1e-14})
    vals.append(r.fun)
vals = np.sort(vals)
print(json.dumps({'graph': spec, 'N': N, 'd': d, 'TH': TH, 'starts': starts, 'best': float(vals[0]), 'q': [float(v) for v in vals[:3]]}))
