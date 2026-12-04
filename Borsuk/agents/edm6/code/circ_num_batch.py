#!/usr/bin/env python3
"""edm6 batch numerics for circulant candidates Cay(Z_N, +-S) in R^d (not proofs):
 real: diameter-subgraph realisation penalty (unit edges, all pairs <= 1, coincidences allowed), STARTS random starts;
 vc:   Lemma RV rank-d vector colouring penalty sum_edges max(<a_u,a_v> + 1/d, 0)^2, STARTS random starts.
Usage: circ_num_batch.py IN.jsonl d STARTS_REAL STARTS_VC SEED PART NPARTS OUT.jsonl   (processes lines i with i % NPARTS == PART)"""
import sys, json, time, numpy as np
from scipy.optimize import minimize
IN, d, SR, SV, seed, part, nparts, OUT = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5]), int(sys.argv[6]), int(sys.argv[7]), sys.argv[8]
rng = np.random.default_rng(seed + 1000 * part)
def mk(N, S):
    SS = set(S) | {N - s for s in S}
    A = np.zeros((N, N), bool)
    for u in range(N):
        for s in SS: A[u, (u + s) % N] = True
    return A
def real_pen(A, starts):
    n = len(A); NE = ~A; np.fill_diagonal(NE, False)
    def f(z):
        X = z.reshape(n, d); G = X @ X.T; n2 = np.diag(G); S = n2[:, None] + n2[None, :] - 2 * G
        R = np.where(A, S - 1.0, 0.0) + np.where(NE, np.maximum(S - 1.0, 0.0), 0.0)
        return 0.25 * np.sum(R * R), (2.0 * (np.sum(R, 1)[:, None] * X - R @ X)).ravel()
    best = np.inf
    for _ in range(starts):
        r = minimize(f, (rng.normal(size=(n, d)) / np.sqrt(2.0 * d)).ravel(), jac=True, method='L-BFGS-B', options={'maxiter': 20000, 'maxcor': 30, 'ftol': 1e-20, 'gtol': 1e-13})
        best = min(best, r.fun)
    return float(best)
def vc_pen(A, starts):
    n = len(A); t = 1.0 / d
    def f(z):
        Z = z.reshape(n, d); nr = np.linalg.norm(Z, axis=1); U = Z / nr[:, None]; G = U @ U.T
        R = np.where(A, np.maximum(G + t, 0.0), 0.0)
        gU = 2 * (R @ U); gZ = (gU - np.sum(gU * U, 1)[:, None] * U) / nr[:, None]
        return 0.5 * np.sum(R * R), gZ.ravel()
    best = np.inf
    for _ in range(starts):
        r = minimize(f, rng.normal(size=n * d), jac=True, method='L-BFGS-B', options={'maxiter': 20000, 'maxcor': 30, 'ftol': 1e-20, 'gtol': 1e-13})
        best = min(best, r.fun)
    return float(best)
out = open(OUT, 'w'); t0 = time.time()
for i, line in enumerate(open(IN)):
    if i % nparts != part: continue
    rec = json.loads(line); A = mk(rec['N'], rec['S'])
    rec['real_best'] = real_pen(A, SR) if SR > 0 else None
    rec['vc_best'] = vc_pen(A, SV) if SV > 0 else None
    rec['sec'] = round(time.time() - t0, 1)
    out.write(json.dumps(rec) + '\n'); out.flush()
