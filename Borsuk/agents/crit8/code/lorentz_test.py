#!/usr/bin/env python3
"""Relaxation test for G = C_n[K_m]: vectors y_u in R^{p,1} (form diag(1..1,-1)), <y_u,y_u> = 1, <y_u,y_v> = 0 on edges.
MODE bare: nothing else; pos: <y_u,y_v> >= 0 on non-edges; box: 0 <= <.> <= 1 on non-edges.
(box = Gram matrix M with pos(M) <= p, neg(M) <= 1, M = 1 on diag, 0 on edges, in [0,1] elsewhere: the K4-type relaxation.)
Usage: lorentz_test.py n m p MODE STARTS SEED"""
import sys, json, numpy as np
from scipy.optimize import minimize
n, m, p, MODE, starts, seed = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), sys.argv[4], int(sys.argv[5]), int(sys.argv[6])
N = n * m; D = p + 1
A = np.zeros((N, N), bool)
for u in range(N):
    for v in range(N):
        i, j = u // m, v // m
        if u != v and (i == j or (i - j) % n in (1, n - 1)): A[u, v] = True
NE = (~A) & (~np.eye(N, dtype=bool))
eta = np.ones(D); eta[-1] = -1.0
rng = np.random.default_rng(seed)
def f(z):
    Y = z.reshape(N, D); G = (Y * eta) @ Y.T
    R = np.zeros((N, N))
    np.fill_diagonal(R, np.diag(G) - 1.0)
    R[A] = G[A]
    if MODE in ('pos', 'box'):
        R[NE] = np.minimum(G[NE], 0.0)
    if MODE == 'box':
        R[NE] += np.maximum(G[NE] - 1.0, 0.0)
    val = np.sum(R * R)
    grad = 4 * (R @ Y) * eta   # d/dY of sum R_uv^2 with R symmetric: 2 * sum_v R_uv * 2 * eta*y_v ... (diag counted once)
    # correct the diagonal: d/dy_u (G_uu-1)^2 = 2(G_uu-1)*2*eta*y_u ; off-diagonal pairs counted twice in sum -> 2*2*R_uv*eta*y_v
    return val, grad.ravel()
best = np.inf; vals = []
for s in range(starts):
    Y0 = rng.normal(size=(N, D)) / np.sqrt(D)
    r = minimize(f, Y0.ravel(), jac=True, method='L-BFGS-B', options={'maxiter': 30000, 'maxcor': 30, 'ftol': 1e-16, 'gtol': 1e-13})
    vals.append(r.fun); best = min(best, r.fun)
print(json.dumps({'n': n, 'm': m, 'p': p, 'mode': MODE, 'starts': starts, 'best': best, 'median': float(np.median(vals))}))
