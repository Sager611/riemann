#!/usr/bin/env python3
"""f_{k+1}(E^d) search (agent crit8c): n points in R^d, all squared distances <= 1, and EVERY (k+1)-subset contains a pair at
distance exactly 1 (=> the diameter graph has alpha <= k, so chi >= n/k).  Coincidences allowed (homomorphic images).
Penalty = sum_pairs max(s-1,0)^2 + sum_Q max(min_{pairs in Q}(1-s), 0)^2,  s = squared distance (hard min; L-BFGS).
Usage: fk.py n d k STARTS SEED [init]   init: rand (default) | simplex (k-fold simplex + noise)   env FK_OUT (best .npy)"""
import os as _paths_os
from tempfile import gettempdir as _paths_tmp
import sys, os, json, itertools, time, numpy as np
from scipy.optimize import minimize
n, d, k, starts, seed = (int(x) for x in sys.argv[1:6])
init = sys.argv[6] if len(sys.argv) > 6 else 'rand'
out = os.environ.get('FK_OUT', (_paths_os.path.join(_paths_tmp(), 'fk_best.npy')))
iu, ju = np.triu_indices(n, 1); P = len(iu); pid = -np.ones((n, n), int); pid[iu, ju] = np.arange(P); pid[ju, iu] = np.arange(P)
Q = np.array(list(itertools.combinations(range(n), k + 1)), dtype=np.int32)
PQ = np.array([[pid[q[a], q[b]] for a in range(k + 1) for b in range(a + 1, k + 1)] for q in Q], dtype=np.int32)
rng = np.random.default_rng(seed)
def f(z):
    X = z.reshape(n, d); D = X[iu] - X[ju]; s = np.sum(D * D, 1)
    over = np.maximum(s - 1.0, 0.0)
    M = 1.0 - s[PQ]; am = np.argmin(M, 1); mn = M[np.arange(len(Q)), am]; r = np.maximum(mn, 0.0)
    val = float(np.sum(over * over) + np.sum(r * r))
    gs = 2 * over; np.add.at(gs, PQ[np.arange(len(Q)), am], -2 * r)
    G = gs[:, None] * 2 * D; gX = np.zeros_like(X); np.add.at(gX, iu, G); np.add.at(gX, ju, -G)
    return val, gX.ravel()
def x0():
    if init == 'simplex':
        V = np.eye(d + 1)[:, :] - 1.0 / (d + 1); V /= np.sqrt(2.0)   # unit simplex in the hyperplane sum=0 of R^{d+1}
        Bq, _ = np.linalg.qr(np.vstack([np.ones(d + 1), np.eye(d + 1)[:-1]]).T); B = Bq[:, 1:]
        S = V @ B; pts = np.array([S[i % (d + 1)] for i in range(n)])
        return (pts + 0.05 * rng.normal(size=pts.shape)).ravel()
    return (rng.normal(size=(n, d)) * 0.33).ravel()
t0 = time.time(); vals = []; best = (np.inf, None)
for s in range(starts):
    r = minimize(f, x0(), jac=True, method='L-BFGS-B', options={'maxiter': 30000, 'maxcor': 30, 'ftol': 1e-22, 'gtol': 1e-15})
    vals.append(r.fun)
    if r.fun < best[0]: best = (r.fun, r.x)
    if best[0] < 1e-28: break
X = best[1].reshape(n, d); np.save(out, X)
D = X[iu] - X[ju]; s = np.sum(D * D, 1)
print(json.dumps({'n': n, 'd': d, 'k': k, 'init': init, 'starts': len(vals), 'best': float(best[0]), 'q': sorted(vals)[:6],
                  'max_s': float(s.max()), 'unit_pairs(|s-1|<1e-6)': int(np.sum(np.abs(s - 1) < 1e-6)), 'min_s': float(s.min()), 'sec': round(time.time() - t0, 1)}))
