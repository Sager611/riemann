#!/usr/bin/env python3
"""evalcf.py (agent crux3): CF0_4 / UB_4 on a given (exact, certified) admissible set: best central simplex fan value
t_CF(X) = min over rotations Q in O(4) of the max X-diameter of a cell (random rotations + Nelder-Mead on the 6 so(4) parameters,
both orientations), and E(X, T) / P_good(X, T) on a Haar sample.  Usage: evalcf.py SET.npy NROT NNM SEED T1,T2,..."""
import sys, json, numpy as np
from scipy.optimize import minimize
from scipy.linalg import expm
X = np.load(sys.argv[1])[:, :4]; NR, NNM, seed = int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]); Ts = [float(t) for t in sys.argv[5].split(',')]
rng = np.random.default_rng(seed)
s5 = np.sqrt(5); V5 = np.vstack([s5 / 2 * np.eye(4) + (1 - s5) / 8, -0.5 * np.ones((1, 4))]); V5 /= np.linalg.norm(V5, axis=1, keepdims=True)
iu = np.triu_indices(4, 1); REF = np.diag([1.0, 1, 1, -1])
n2 = (X * X).sum(1); D = np.sqrt(np.maximum(n2[:, None] + n2[None] - 2 * X @ X.T, 0))
def mat(p, refl): A = np.zeros((4, 4)); A[iu] = p; A = A - A.T; M = expm(A); return M @ REF if refl else M
def worst(p, refl):
    cl = np.argmax(X @ (V5 @ mat(p, refl).T).T, 1); w = 0.0
    for k in range(5):
        I = np.flatnonzero(cl == k)
        if len(I) > 1: w = max(w, D[np.ix_(I, I)].max())
    return w
best = 9
for refl in (False, True):
    cand = [rng.normal(size=6) * 2 for _ in range(NR)]; vals = np.array([worst(p, refl) for p in cand])
    for k in np.argsort(vals)[:NNM]:
        res = minimize(lambda p: worst(p, refl), cand[k], method='Nelder-Mead', options={'maxiter': 1500, 'xatol': 1e-6, 'fatol': 1e-7})
        best = min(best, res.fun, vals[k])
# UB measure on a Haar sample
def haar(n):
    M = rng.normal(size=(n, 4, 4)); Qs, Rs = np.linalg.qr(M); return Qs * np.sign(np.diagonal(Rs, axis1=1, axis2=2))[:, None, :]
import os
NH = int(os.environ.get('NHAAR', '20000')); DIRS = np.einsum('kd,ned->nke', V5, haar(NH)).astype(np.float32)
CL = np.vstack([np.argmax(np.einsum('pd,nkd->pnk', X[s:s + 200].astype(np.float32), DIRS), 2).astype(np.int8) for s in range(0, len(X), 200)])
out = {'set': sys.argv[1], 'n': len(X), 't_CF_best_central_fan': round(float(best), 5)}
for T in Ts:
    I, J = np.nonzero(np.triu(D >= T, 1)); bad = np.zeros((CL.shape[1], 5), bool)
    for s in range(0, len(I), 3000):
        same = CL[I[s:s + 3000]] == CL[J[s:s + 3000]]
        for k in range(5): bad[:, k] |= np.any(same & (CL[I[s:s + 3000]] == k), 0)
    out['E_%s' % T] = round(float(bad.sum(1).mean()), 4); out['Pgood_%s' % T] = round(float((~bad.any(1)).mean()), 4)
print(json.dumps(out), flush=True)
