#!/usr/bin/env python3
"""Analyse realisations of C7[K4] in R^d: maximise the non-edge margin t (non-edges <= 1 - t, edges = 1) by
penalty continuation, then report circumradius, eps_u = R^2 - |x_u - o|^2, centre structure, inertia of M = J - D.
Usage: c7k4_margin.py d STARTS SEED T"""
import sys, json, numpy as np
from scipy.optimize import minimize
d, starts, seed, T = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), float(sys.argv[4])
n, m = 7, 4; N = n * m
blk = np.arange(N) // m
dist = np.abs(blk[:, None] - blk[None, :]); dist = np.minimum(dist, n - dist)
A = (dist <= 1) & ~np.eye(N, dtype=bool); NE = dist >= 2
rng = np.random.default_rng(seed)
def f(z, t):
    X = z.reshape(N, d); G = X @ X.T; n2 = np.diag(G); S = n2[:, None] + n2[None, :] - 2 * G
    R = np.zeros((N, N)); R[A] = S[A] - 1.0
    V = np.maximum(S - 1.0 + t, 0.0); R[NE] = V[NE]
    return 0.5 * np.sum(R * R), (4 * (R.sum(1)[:, None] * X - R @ X)).ravel()
best = (np.inf, None)
for s in range(starts):
    X0 = rng.normal(size=(N, d)) / np.sqrt(2.0 * d)
    r = minimize(f, X0.ravel(), args=(T,), jac=True, method='L-BFGS-B', options={'maxiter': 40000, 'maxcor': 30, 'ftol': 1e-17, 'gtol': 1e-13})
    if r.fun < best[0]: best = (r.fun, r.x)
X = best[1].reshape(N, d)
G = X @ X.T; n2 = np.diag(G); S = n2[:, None] + n2[None, :] - 2 * G
out = {'d': d, 'T': T, 'pen': best[0], 'edge_dev': float(np.max(np.abs(S[A] - 1))), 'nonedge_max': float(S[NE].max()), 'min_sep2': float(S[~np.eye(N, dtype=bool)].min())}
# minimal enclosing ball (approx) via simple iterative algorithm (Badoiu-Clarkson style) then refine with scipy
o = X.mean(0)
for it in range(20000):
    k = np.argmax(np.sum((X - o) ** 2, 1)); o = o + (X[k] - o) / (it + 2)
from scipy.optimize import minimize as mn
res = mn(lambda c: np.max(np.sum((X - c) ** 2, 1)), o, method='Nelder-Mead', options={'xatol': 1e-12, 'fatol': 1e-14, 'maxiter': 200000, 'maxfev': 400000})
o = res.x; r2 = np.sum((X - o) ** 2, 1); R2 = r2.max()
out['R2'] = float(R2); out['eps'] = [round(float(e), 4) for e in sorted(R2 - r2)]
M = 1 - S; ev = np.linalg.eigvalsh(M); out['pos'] = int(np.sum(ev > 1e-7)); out['neg'] = int(np.sum(ev < -1e-7)); out['negval'] = float(ev.min())
C = np.array([X[blk == i].mean(0) for i in range(n)])
out['|c_i-o|'] = [round(float(np.linalg.norm(c - o)), 4) for c in C]
out['|c_i-c_j|'] = {k: [round(float(np.linalg.norm(C[i] - C[(i + k) % n])), 4) for i in range(n)] for k in (1, 2, 3)}
Xc = X - X.mean(0); out['sv'] = [round(float(x), 4) for x in np.linalg.svd(Xc, compute_uv=False)]
print(json.dumps(out))
np.save('Borsuk/agents/crit8/out/c7k4_d%d_T%g.npy' % (d, T), X)
