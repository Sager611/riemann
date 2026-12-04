#!/usr/bin/env python3
"""edm6: spherical Yi test. n unit vectors z_i in R^r with <z_i,z_j> >= 0 and among any (k+1) two orthogonal.
penalty = sum_Q min_{pairs in Q} <z_i,z_j>^2 (hard min) + W * sum_pairs min(<z_i,z_j>,0)^2.  Usage: sph_yi.py n r k STARTS SEED"""
import sys, itertools, json, time, numpy as np
from scipy.optimize import minimize
n, r, k, starts, seed = map(int, sys.argv[1:6]); W = 10.0
rng = np.random.default_rng(seed)
iu, ju = np.triu_indices(n, 1); P = len(iu); pid = -np.ones((n, n), int); pid[iu, ju] = np.arange(P); pid[ju, iu] = np.arange(P)
Q = np.array(list(itertools.combinations(range(n), k + 1)), dtype=np.int32)
PQ = np.array([[pid[q[a], q[b]] for a in range(k + 1) for b in range(a + 1, k + 1)] for q in Q], dtype=np.int32)
def f(z):
    Z = z.reshape(n, r); nr = np.linalg.norm(Z, axis=1); U = Z / nr[:, None]
    ip = np.sum(U[iu] * U[ju], 1)
    sq = ip * ip; M = sq[PQ]; am = np.argmin(M, 1); mn = M[np.arange(len(Q)), am]
    val = float(np.sum(mn))
    gp = np.zeros(P); np.add.at(gp, PQ[np.arange(len(Q)), am], 2 * ip[PQ[np.arange(len(Q)), am]])
    neg = np.minimum(ip, 0); val += W * float(np.sum(neg * neg)); gp += W * 2 * neg
    gU = np.zeros_like(U); np.add.at(gU, iu, gp[:, None] * U[ju]); np.add.at(gU, ju, gp[:, None] * U[iu])
    gZ = (gU - np.sum(gU * U, 1)[:, None] * U) / nr[:, None]
    return val, gZ.ravel()
best = (np.inf, None); t0 = time.time(); vals = []
for s in range(starts):
    x0 = np.abs(rng.normal(size=n * r)) if s % 2 else rng.normal(size=n * r)
    res = minimize(f, x0, jac=True, method='L-BFGS-B', options={'maxiter': 20000, 'ftol': 1e-22, 'gtol': 1e-15})
    vals.append(res.fun)
    if res.fun < best[0]: best = (res.fun, res.x)
    if best[0] < 1e-20: break
print(json.dumps({'n': n, 'r': r, 'k': k, 'starts': len(vals), 'best': float(best[0]), 'q': sorted(vals)[:4], 'sec': round(time.time() - t0, 1)}))
