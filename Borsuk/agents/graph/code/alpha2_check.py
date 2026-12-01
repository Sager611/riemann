#!/usr/bin/env python3
"""Numerical sanity checks for Theorem A (notes/A_alpha2.md).
(1) Search for almost-equidistant diameter sets (all distances <= 1, among any 3 points two at distance 1) of N points in R^d
    by minimising P = sum_triples softmin_pairs (1-|vi-vj|^2)^2 + sum_pairs max(0,|vi-vj|^2-1)^2 (many random starts).
    Theorem A predicts failure (P bounded away from 0) for N = 2d+3 (distinct or not) and that every success has chi <= d+1.
(2) For every success, recompute G, check alpha(G) <= 2, chi(G) = N - nu(H) <= d+1, and the facts F1-F3 numerically.
Usage: alpha2_check.py d N STARTS SEED"""
import sys, itertools, json, numpy as np
from scipy.optimize import minimize
d, N, NS, seed = map(int, sys.argv[1:5]); rng = np.random.default_rng(seed)
T = np.array(list(itertools.combinations(range(N), 3))); Pp = np.array(list(itertools.combinations(range(N), 2)))
pidx = {tuple(p): k for k, p in enumerate(Pp.tolist())}
TP = np.array([[pidx[(a, b)], pidx[(a, c)], pidx[(b, c)]] for a, b, c in T.tolist()])
beta = 200.0
def f(z):
    X = z.reshape(N, d); D = X[Pp[:, 0]] - X[Pp[:, 1]]; s = (D * D).sum(1)
    e = (1 - s) ** 2                          # zero iff unit pair
    E = e[TP]; m = E.min(1, keepdims=True); w = np.exp(-beta * (E - m)); sm = (w * E).sum(1) / w.sum(1)
    val = sm.sum(); ex = np.maximum(s - 1, 0); val += (ex * ex).sum() * 10
    # gradient by finite structure: use autograd-free approach via numerical derivative of softmin weights (approx: treat w fixed)
    gE = np.zeros_like(e); np.add.at(gE, TP.ravel(), (w / w.sum(1, keepdims=True)).ravel())
    gs = gE * (-2) * (1 - s) + 20 * ex
    G = (2 * gs)[:, None] * D; g = np.zeros_like(X); np.add.at(g, Pp[:, 0], G); np.add.at(g, Pp[:, 1], -G)
    return val, g.ravel()
def nu(n, adj):
    from functools import lru_cache
    @lru_cache(maxsize=None)
    def h(mask):
        if mask == 0: return 0
        i = (mask & -mask).bit_length() - 1; rest = mask & ~(1 << i); best = h(rest); m = adj[i] & rest
        while m:
            j = (m & -m).bit_length() - 1; best = max(best, 1 + h(rest & ~(1 << j))); m &= m - 1
        return best
    return h((1 << n) - 1)
best = np.inf; succ = []
for st in range(NS):
    z0 = rng.normal(size=N * d) * 0.4
    r = minimize(f, z0, jac=True, method='L-BFGS-B', options={'maxiter': 5000, 'gtol': 1e-12, 'ftol': 1e-15})
    X = r.x.reshape(N, d); Dm = ((X[:, None] - X[None]) ** 2).sum(-1)
    diam2 = Dm.max(); X = X / np.sqrt(diam2); Dm = Dm / diam2      # rescale to diameter 1
    unit = np.abs(Dm - 1) < 1e-6; np.fill_diagonal(unit, False)
    ok = all(unit[a, b] or unit[a, c] or unit[b, c] for a, b, c in T.tolist())
    best = min(best, r.fun)
    if ok:
        adj = tuple(sum(1 << j for j in range(N) if j != i and not unit[i, j]) for i in range(N))
        chi = N - nu(N, adj); M = 1 - Dm; ev = np.linalg.eigvalsh(M)
        mind = np.sqrt(np.min(Dm + np.eye(N) * 9))
        succ.append({'chi': int(chi), 'neg_eigs': int((ev < -1e-8).sum()), 'rank': int((np.abs(ev) > 1e-6).sum()), 'min_dist': round(float(mind), 4)})
print(json.dumps({'d': d, 'N': N, 'starts': NS, 'best_penalty': float(best), 'successes': len(succ),
                  'max_chi': max([s['chi'] for s in succ], default=None), 'examples': succ[:5]}))
