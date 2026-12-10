#!/usr/bin/env python3
"""Search for k-diametral configurations (Bezdek-Lángi; Yi 2026): N points in R^d, all distances <= 1, every k points contain a
pair at distance exactly 1 (alpha(G) <= k-1, repetitions allowed).  If N > (k-1)(d+1), such a configuration has
chi(G) >= N/(k-1) > d+1: a Borsuk counterexample (counting type, beta_f(E^d) > d+1).
Penalty P = sum_{k-subsets} softmin_{pairs} (1-s_ij)^2 + 10 sum_pairs max(0, s_ij-1)^2, s = squared distances; L-BFGS from random
starts (gradient with frozen softmin weights, exact as beta -> inf).  After each run: rescale to diameter 1, check alpha <= k-1
exactly (tol 1e-6) by brute force over k-subsets.
Usage: kdiam_search.py d k N STARTS SEED [beta]"""
import os as _paths_os
import sys, itertools, json, time, numpy as np
from scipy.optimize import minimize
d, k, N, NS, seed = map(int, sys.argv[1:6]); beta = float(sys.argv[6]) if len(sys.argv) > 6 else 300.0
rng = np.random.default_rng(seed); t0 = time.time()
Pp = np.array(list(itertools.combinations(range(N), 2))); pid = -np.ones((N, N), int)
for q, (a, b) in enumerate(Pp.tolist()): pid[a, b] = pid[b, a] = q
S = np.array(list(itertools.combinations(range(N), k)))
SP = np.stack([pid[S[:, a], S[:, b]] for a, b in itertools.combinations(range(k), 2)], 1)   # subsets x pairs
def f(z):
    X = z.reshape(N, d); D = X[Pp[:, 0]] - X[Pp[:, 1]]; s = (D * D).sum(1)
    e = (1 - s) ** 2; E = e[SP]; m = E.min(1, keepdims=True); w = np.exp(-beta * (E - m)); w /= w.sum(1, keepdims=True)
    val = (w * E).sum(); ex = np.maximum(s - 1, 0); val += 10 * (ex * ex).sum()
    gE = np.bincount(SP.ravel(), weights=w.ravel(), minlength=len(Pp))
    gs = gE * (-2) * (1 - s) + 20 * ex
    G = (2 * gs)[:, None] * D; g = np.zeros_like(X); np.add.at(g, Pp[:, 0], G); np.add.at(g, Pp[:, 1], -G)
    return val, g.ravel()
best = (np.inf, None); found = []
for st in range(NS):
    z0 = rng.normal(size=N * d) * rng.uniform(0.25, 0.5)
    r = minimize(f, z0, jac=True, method='L-BFGS-B', options={'maxiter': 20000, 'gtol': 1e-13, 'ftol': 1e-16})
    X = r.x.reshape(N, d); Dm = ((X[:, None] - X[None]) ** 2).sum(-1); X = X / np.sqrt(Dm.max()); Dm = Dm / Dm.max()
    unit = np.abs(Dm - 1) < 1e-6
    ok = bool(unit[S[:, :, None], S[:, None, :]].any(axis=(1, 2)).all())
    if r.fun < best[0]: best = (r.fun, X)
    if ok: found.append(X.tolist())
    if ok: break
out = {'d': d, 'k': k, 'N': N, 'bound_(k-1)(d+1)': (k - 1) * (d + 1), 'starts_run': st + 1, 'best_penalty': float(best[0]),
       'found': len(found), 'sec': round(time.time() - t0, 1)}
print(json.dumps(out))
if found: json.dump(found[0], open('Borsuk/agents/graph/kdiam_found_d%d_k%d_N%d.json' % (d, k, N), 'w'))
np.save((_paths_os.environ.get('RIEMANN_PATH_4BA1A8AF8F', 'input-4ba1a8af8f-%d-%d-%d')) % (d, k, N), best[1])
