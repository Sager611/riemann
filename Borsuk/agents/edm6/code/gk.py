#!/usr/bin/env python3
"""g_k(d) test (agent crit8c): n unit vectors in R^d such that EVERY (k+1)-subset contains a 'far' pair (<a_u,a_v> <= -t).
Equivalently the near-graph (ip > -t) is K_{k+1}-free, i.e. the far-graph F has alpha(F) <= k and passes RV_d (t = 1/d).
Penalty = sum_Q max(min_{pairs in Q} ip + t + margin, 0)^2  (hard min, piecewise smooth; L-BFGS).
Usage: gk.py n d k STARTS SEED [t] [margin]   -> best penalty; saves best vectors to OUT (env GK_OUT, default [local path])"""
import os as _paths_os
from tempfile import gettempdir as _paths_tmp
import sys, os, json, itertools, time, numpy as np
from scipy.optimize import minimize
n, d, k, starts, seed = (int(x) for x in sys.argv[1:6])
t = float(sys.argv[6]) if len(sys.argv) > 6 else 1.0 / d
margin = float(sys.argv[7]) if len(sys.argv) > 7 else 0.0
out = os.environ.get('GK_OUT', (_paths_os.path.join(_paths_tmp(), 'gk_best.npy')))
iu, ju = np.triu_indices(n, 1); P = len(iu); pid = -np.ones((n, n), int); pid[iu, ju] = np.arange(P); pid[ju, iu] = np.arange(P)
Q = np.array(list(itertools.combinations(range(n), k + 1)), dtype=np.int32)
pairs_in_Q = np.array([[pid[q[a], q[b]] for a in range(k + 1) for b in range(a + 1, k + 1)] for q in Q], dtype=np.int32)
rng = np.random.default_rng(seed)
def f(z):
    Z = z.reshape(n, d); nr = np.linalg.norm(Z, axis=1); U = Z / nr[:, None]
    ip = np.sum(U[iu] * U[ju], 1)
    M = ip[pairs_in_Q]; am = np.argmin(M, 1); mn = M[np.arange(len(Q)), am]
    r = np.maximum(mn + t + margin, 0.0); val = float(np.sum(r * r))
    gp = np.zeros(P); np.add.at(gp, pairs_in_Q[np.arange(len(Q)), am], 2 * r)
    gU = np.zeros_like(U); np.add.at(gU, iu, gp[:, None] * U[ju]); np.add.at(gU, ju, gp[:, None] * U[iu])
    gZ = (gU - np.sum(gU * U, 1)[:, None] * U) / nr[:, None]
    return val, gZ.ravel()
t0 = time.time(); vals = []; best = (np.inf, None)
for s in range(starts):
    r = minimize(f, rng.normal(size=n * d), jac=True, method='L-BFGS-B', options={'maxiter': 20000, 'maxcor': 30, 'ftol': 1e-22, 'gtol': 1e-15})
    vals.append(r.fun)
    if r.fun < best[0]: best = (r.fun, r.x)
    if best[0] == 0.0: break
Z = best[1].reshape(n, d); U = Z / np.linalg.norm(Z, axis=1)[:, None]; np.save(out, U)
ip = np.sum(U[iu] * U[ju], 1); M = ip[pairs_in_Q].min(1)
print(json.dumps({'n': n, 'd': d, 'k': k, 't': t, 'margin': margin, 'starts': len(vals), 'best': float(best[0]), 'q': sorted(vals)[:5],
                  'worst_Q_min_ip': float(M.max()), 'far_pairs': int(np.sum(ip <= -t)), 'sec': round(time.time() - t0, 1)}))
