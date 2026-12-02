#!/usr/bin/env python3
"""Lorentzian relaxation for C_n[K_m]: y_u in R^{p,1}, <y_u,y_u>=1, <y_u,y_v>=0 on edges; sign constraints on chosen non-edges.
MODE: bare | pos (all non-edges >= 0) | pos2 (only cyclic distance 2 >= 0) | pos3 (only distance 3) | posK (distance K>=0)
Also reports the structure of the best solution: per i, singular values of C_i = <F_i, F_{i+2}> and spectrum of I - C^T C.
Usage: lorentz2.py n m p MODE STARTS SEED [SAVE.npy]"""
import sys, json, numpy as np
from scipy.optimize import minimize
n, m, p, MODE, starts, seed = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), sys.argv[4], int(sys.argv[5]), int(sys.argv[6])
SAVE = sys.argv[7] if len(sys.argv) > 7 else None
N = n * m; D = p + 1
blk = np.arange(N) // m
dist = np.abs(blk[:, None] - blk[None, :]); dist = np.minimum(dist, n - dist)
A = (dist <= 1) & ~np.eye(N, dtype=bool)
NE = (dist >= 2)
if MODE == 'bare': SG = np.zeros((N, N), bool)
elif MODE == 'pos': SG = NE
else: SG = NE & (dist == int(MODE[3:]))
eta = np.ones(D); eta[-1] = -1.0
rng = np.random.default_rng(seed)
def f(z):
    Y = z.reshape(N, D); G = (Y * eta) @ Y.T
    R = np.zeros((N, N))
    np.fill_diagonal(R, np.diag(G) - 1.0)
    R[A] = G[A]
    R[SG] = np.minimum(G[SG], 0.0)
    val = np.sum(R * R)
    grad = 4 * (R @ Y) * eta
    return val, grad.ravel()
best = (np.inf, None); vals = []
for s in range(starts):
    Y0 = rng.normal(size=(N, D)) / np.sqrt(D)
    r = minimize(f, Y0.ravel(), jac=True, method='L-BFGS-B', options={'maxiter': 40000, 'maxcor': 30, 'ftol': 1e-17, 'gtol': 1e-14})
    vals.append(r.fun)
    if r.fun < best[0]: best = (r.fun, r.x.reshape(N, D))
Y = best[1]; G = (Y * eta) @ Y.T
out = {'n': n, 'm': m, 'p': p, 'mode': MODE, 'starts': starts, 'best': best[0], 'median': float(np.median(vals))}
if m > 1:
    st = []
    for i in range(n):
        Fi = list(range(i * m, i * m + m)); Fj = [((i + 2) % n) * m + b for b in range(m)]
        C = G[np.ix_(Fi, Fj)]
        sv = np.linalg.svd(C, compute_uv=False)
        L = np.eye(m) - C.T @ C
        ev = np.linalg.eigvalsh(L)
        st.append({'sv': [round(float(x), 4) for x in sv], 'evL': [round(float(x), 4) for x in ev], 'minC': round(float(C.min()), 4)})
    out['struct'] = st
    ev = np.linalg.eigvalsh(G); out['eigM'] = [round(float(x), 4) for x in ev[ev > 1e-6]] + ['neg'] + [round(float(x), 4) for x in ev[ev < -1e-6]]
print(json.dumps(out))
if SAVE: np.save(SAVE, Y)
