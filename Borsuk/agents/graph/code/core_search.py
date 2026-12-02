#!/usr/bin/env python3
"""Minimal numerically non-realisable subgraphs (agent graph, prediction P4).
For a graph H (from critsub_SG92.jsonl, trial T) test realisability in R^d (edges at distance 1, all pairs <= 1) by penalty
minimisation (STARTS random starts); then greedily delete vertices while the induced subgraph stays non-realisable
(min penalty > THR), to find a small obstruction core.  Prints the core (vertex labels = stable 2-subsets) and its penalty.
Usage: core_search.py critsub.jsonl TRIAL d STARTS THR SEED"""
import sys, json, numpy as np
from scipy.optimize import minimize
fn, T, d, NS, THR, seed = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]), float(sys.argv[5]), int(sys.argv[6])
rng = np.random.default_rng(seed)
rec = [json.loads(l) for l in open(fn)][T]
V = [tuple(v) for v in rec['verts']]; E = [tuple(e) for e in rec['edges']]
def pen(vs, starts):
    idx = {v: i for i, v in enumerate(vs)}; n = len(vs)
    Es = {(idx[a], idx[b]) if idx[a] < idx[b] else (idx[b], idx[a]) for a, b in E if a in idx and b in idx}
    P = np.array([(i, j) for i in range(n) for j in range(i + 1, n)]); isE = np.array([(i, j) in Es for i, j in P])
    def f(z):
        X = z.reshape(n, d); D = X[P[:, 0]] - X[P[:, 1]]; s = (D * D).sum(1) - 1
        r = np.where(isE, s, np.maximum(s, 0)); val = (r * r).sum()
        G = (4 * r)[:, None] * D; g = np.zeros_like(X); np.add.at(g, P[:, 0], G); np.add.at(g, P[:, 1], -G)
        return val, g.ravel()
    best = np.inf
    for st in range(starts):
        r = minimize(f, rng.normal(size=n * d) * rng.uniform(0.2, 0.5), jac=True, method='L-BFGS-B', options={'maxiter': 20000, 'gtol': 1e-14, 'ftol': 1e-16})
        best = min(best, r.fun)
        if best < THR: break
    return best
full = list(range(len(V)))
p0 = pen(full, NS)
print(json.dumps({'trial': T, 'd': d, 'n': len(V), 'pen_full': p0}), flush=True)
cur = full[:]
order = list(rng.permutation(full))
changed = True
while changed:
    changed = False
    for v in list(order):
        if v not in cur: continue
        trial = [u for u in cur if u != v]
        if pen(trial, NS) > THR:
            cur = trial; changed = True
            print(json.dumps({'removed': int(v), 'size': len(cur)}), flush=True)
pc = pen(cur, NS * 2)
core_E = [(a, b) for a, b in E if a in cur and b in cur]
print(json.dumps({'trial': T, 'd': d, 'core_size': len(cur), 'core_edges': len(core_E), 'core_pen': pc, 'core_vertices': [list(V[v]) for v in cur], 'core_idx': cur}), flush=True)
