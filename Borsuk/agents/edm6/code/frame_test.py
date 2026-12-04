#!/usr/bin/env python3
"""edm6: test the 'Rosenfeld frame bound' needed for spherical Yi: z0, z1..zm unit in R^D, all <.,.> >= 0, among any 3 of z1..zm two
orthogonal. Maximise S = sum_j <z0,zj>^2. Penalty-constrained: maximise S - W*(sum_T min_pairs ip^2 + sum min(ip,0)^2). Usage: frame_test.py m D STARTS SEED"""
import sys, itertools, json, numpy as np
from scipy.optimize import minimize
m, D, starts, seed = map(int, sys.argv[1:5]); rng = np.random.default_rng(seed)
n = m + 1
iu, ju = np.triu_indices(n, 1); P = len(iu); pid = -np.ones((n, n), int); pid[iu, ju] = np.arange(P); pid[ju, iu] = np.arange(P)
T = np.array(list(itertools.combinations(range(1, n), 3)), dtype=np.int32)
PT = np.array([[pid[t[a], t[b]] for a in range(3) for b in range(a + 1, 3)] for t in T], dtype=np.int32) if len(T) else np.zeros((0, 3), np.int32)
z0p = np.array([pid[0, j] for j in range(1, n)])
def f(z, W):
    Z = z.reshape(n, D); nr = np.linalg.norm(Z, axis=1); U = Z / nr[:, None]
    ip = np.sum(U[iu] * U[ju], 1)
    gp = np.zeros(P); val = 0.0
    S = np.sum(ip[z0p] ** 2); val -= S; gp[z0p] -= 2 * ip[z0p]
    if len(T):
        sq = ip * ip; M = sq[PT]; am = np.argmin(M, 1); idx = PT[np.arange(len(T)), am]
        val += W * float(np.sum(M[np.arange(len(T)), am])); np.add.at(gp, idx, W * 2 * ip[idx])
    neg = np.minimum(ip, 0); val += W * float(np.sum(neg * neg)); gp += W * 2 * neg
    gU = np.zeros_like(U); np.add.at(gU, iu, gp[:, None] * U[ju]); np.add.at(gU, ju, gp[:, None] * U[iu])
    gZ = (gU - np.sum(gU * U, 1)[:, None] * U) / nr[:, None]
    return val, gZ.ravel()
best = -1; bestviol = None
for s in range(starts):
    z = np.abs(rng.normal(size=n * D))
    for W in (10, 100, 1000, 1e4, 1e5):
        z = minimize(f, z, args=(W,), jac=True, method='L-BFGS-B', options={'maxiter': 20000, 'ftol': 1e-22, 'gtol': 1e-14}).x
    Z = z.reshape(n, D); U = Z / np.linalg.norm(Z, axis=1)[:, None]; G = U @ U.T
    S = float(np.sum(G[0, 1:] ** 2))
    viol_tri = max([min(G[a, b] ** 2 for a, b in itertools.combinations(t, 2)) for t in T]) if len(T) else 0.0
    viol_neg = float(max(0, -G.min()))
    if viol_tri < 1e-10 and viol_neg < 1e-6 and S > best: best = S; bestviol = (viol_tri, viol_neg)
print(json.dumps({'m': m, 'D': D, 'starts': starts, 'max_S_feasible': best, 'viol': bestviol}))
