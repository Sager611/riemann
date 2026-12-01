#!/usr/bin/env python3
"""Inspect a numerical realisation: circumradius (miniball), spread of |x - c|, full diameter graph at tolerance,
chromatic number bounds (SAT for K = 4..8), clique number, rank of the affine hull.  Usage: inspect_real.py FILE.npy [TOL]"""
import sys, json, itertools, numpy as np
from scipy.optimize import minimize
from pysat.solvers import Cadical153
X = np.load(sys.argv[1]); TOL = float(sys.argv[2]) if len(sys.argv) > 2 else 1e-6
N, d = X.shape
D2 = ((X[:, None] - X[None]) ** 2).sum(-1)
c0 = X.mean(0)
res = minimize(lambda z: z[d], np.r_[c0, D2.max()], constraints=[{'type': 'ineq', 'fun': lambda z: z[d] - ((X - z[:d]) ** 2).sum(1)}], method='SLSQP', options={'ftol': 1e-15, 'maxiter': 1000})
c = res.x[:d]; rad2 = ((X - c) ** 2).sum(1)
E = [(i, j) for i in range(N) for j in range(i + 1, N) if D2[i, j] > 1 - TOL]
def chi_le(K):
    s = Cadical153(); v = lambda i, q: i * K + q + 1
    for i in range(N): s.add_clause([v(i, q) for q in range(K)])
    for (i, j) in E:
        for q in range(K): s.add_clause([-v(i, q), -v(j, q)])
    r = s.solve(); s.delete(); return r
chi = next(K for K in range(1, 12) if chi_le(K))
adj = [set() for _ in range(N)]
for i, j in E: adj[i].add(j); adj[j].add(i)
def maxclique():
    best = 0
    def ext(R, P):
        nonlocal best
        if not P: best = max(best, len(R)); return
        for v in list(P):
            ext(R + [v], P & adj[v]); P = P - {v}
    ext([], set(range(N))); return best
sv = np.linalg.svd(X - X.mean(0), compute_uv=False)
print(json.dumps({'N': N, 'd': d, 'E_full': len(E), 'chi': chi, 'omega': maxclique(), 'r_circ': round(float(res.x[d]), 6),
                  'rad2_range': [round(float(rad2.min()), 6), round(float(rad2.max()), 6)], 'sing_vals': [round(float(s), 5) for s in sv],
                  'deg_range': [min(len(a) for a in adj), max(len(a) for a in adj)], 'maxD2': float(D2.max())}))
