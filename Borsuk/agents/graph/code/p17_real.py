#!/usr/bin/env python3
"""P17 (or any circulant) as a diameter subgraph in R^d: penalty minimisation with many starts, coincident non-adjacent points
allowed (no separation term).  Penalty = sum_edges (s-1)^2 + sum_nonedges max(s-1, 0)^2, s = squared distance.
Start strategies (rotating): 0 random Gaussian; 1 colour-collapse (random proper 5-colouring of H minus two vertices placed
at a regular unit simplex + noise, the two left-over vertices random); 2 spherical vector-colouring lift (optimise unit vectors
with edge inner products <= -1/d, then scale to radius 0.6 + noise).  Writes progress to stderr, final JSON to OUT.
Usage: p17_real.py N S(comma) d SECONDS SEED OUT.json"""
import sys, json, time, numpy as np
from scipy.optimize import minimize
N, S, d, SEC, seed, OUT = int(sys.argv[1]), [int(s) for s in sys.argv[2].split(',')], int(sys.argv[3]), float(sys.argv[4]), int(sys.argv[5]), sys.argv[6]
rng = np.random.default_rng(seed)
SS = set(S) | {N - s for s in S}
A = np.array([[1 if (j - i) % N in SS else 0 for j in range(N)] for i in range(N)])
P = np.array([(i, j) for i in range(N) for j in range(i + 1, N)]); isE = A[P[:, 0], P[:, 1]] > 0
E = P[isE]
def f(z):
    X = z.reshape(N, d); Dv = X[P[:, 0]] - X[P[:, 1]]; s = (Dv * Dv).sum(1)
    r = np.where(isE, s - 1, np.maximum(s - 1, 0)); val = (r * r).sum()
    G = (4 * r)[:, None] * Dv; g = np.zeros_like(X); np.add.at(g, P[:, 0], G); np.add.at(g, P[:, 1], -G)
    return val, g.ravel()
simplex = np.eye(d + 1) / np.sqrt(2); simplex -= simplex.mean(0)
U_, s_, Vt = np.linalg.svd(simplex); simplex = simplex @ Vt[:d].T          # d+1 points in R^d at unit distance
def colour_start():
    # greedy random proper colouring with d+1 colours of H minus some vertices
    order = list(rng.permutation(N)); col = {}
    left = []
    for v in order:
        used = {col[u] for u in col if A[u, v]}
        free = [c for c in range(d + 1) if c not in used]
        if free: col[v] = free[rng.integers(len(free))]
        else: left.append(v)
    X = rng.normal(size=(N, d)) * 0.3
    for v, c in col.items(): X[v] = simplex[c] + rng.normal(size=d) * rng.uniform(0.01, 0.15)
    return X.ravel()
def vecol_start():
    def fv(z):
        X = z.reshape(N, d); nr = np.linalg.norm(X, axis=1); U = X / nr[:, None]
        g_ = (U[E[:, 0]] * U[E[:, 1]]).sum(1) + 1.0 / d; r = np.maximum(g_, 0); val = (r * r).sum()
        GU = np.zeros_like(U); np.add.at(GU, E[:, 0], (2 * r)[:, None] * U[E[:, 1]]); np.add.at(GU, E[:, 1], (2 * r)[:, None] * U[E[:, 0]])
        GX = (GU - (GU * U).sum(1)[:, None] * U) / nr[:, None]
        return val, GX.ravel()
    r = minimize(fv, rng.normal(size=N * d), jac=True, method='L-BFGS-B', options={'maxiter': 3000})
    X = r.x.reshape(N, d); X = X / np.linalg.norm(X, axis=1)[:, None] * rng.uniform(0.55, 0.65)
    return (X + rng.normal(size=X.shape) * 0.02).ravel()
best = (np.inf, None); t0 = time.time(); n = 0; hist = {0: np.inf, 1: np.inf, 2: np.inf}
while time.time() - t0 < SEC:
    strat = n % 3
    z0 = rng.normal(size=N * d) * rng.uniform(0.2, 0.6) if strat == 0 else (colour_start() if strat == 1 else vecol_start())
    r = minimize(f, z0, jac=True, method='L-BFGS-B', options={'maxiter': 20000, 'gtol': 1e-14, 'ftol': 1e-16})
    n += 1; hist[strat] = min(hist[strat], r.fun)
    if r.fun < best[0]:
        best = (r.fun, r.x)
        print(json.dumps({'starts': n, 'best': best[0], 'strategy': strat, 'sec': round(time.time() - t0)}), file=sys.stderr, flush=True)
    if best[0] < 1e-12: break
X = best[1].reshape(N, d)
json.dump({'N': N, 'S': S, 'd': d, 'seed': seed, 'starts': n, 'best': best[0], 'best_by_strategy': {str(k): v for k, v in hist.items()}, 'X': X.tolist()}, open(OUT, 'w'))
