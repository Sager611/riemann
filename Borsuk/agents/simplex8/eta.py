#!/usr/bin/env python3
"""simplex8: enlarged outer body Omega_eta = ⋂_j B(v_j, 1+eta) (regular unit n-simplex), cells = Voronoi cells of v_j.
Barycentric: |x - v_j|^2 = (|lam|^2 - 2 lam_j + 1)/2 <= (1+eta)^2  <=>  |lam|^2 <= 2(1+eta)^2 - 1 + 2 lam_j.
Max |lam - mu|^2 over cell_0 ∩ Omega_eta (multistart SLSQP; starts at two-level points and random).
Usage: eta.py n eta starts seed"""
import sys, json, math, itertools, numpy as np
from scipy.optimize import minimize
n, eta, NS, seed = int(sys.argv[1]), float(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]); N = n + 1; rng = np.random.default_rng(seed)
b = 2 * (1 + eta) ** 2 - 1
def cc(off):
    sl = slice(off, off + N)
    return [{'type': 'eq', 'fun': lambda z, sl=sl: z[sl].sum() - 1.0}, {'type': 'ineq', 'fun': lambda z, sl=sl: z[sl][0] - z[sl][1:]},
            {'type': 'ineq', 'fun': lambda z, sl=sl: b + 2 * z[sl] - z[sl] @ z[sl]}]
cons = cc(0) + cc(N)
def rp():
    if rng.random() < 0.5:
        k = rng.integers(1, N); S = np.r_[0, rng.choice(np.arange(1, N), k - 1, replace=False)]
        l = np.full(N, -rng.uniform(0, 0.4)); l[S] = rng.uniform(0, 0.7)
    else: l = rng.normal(size=N) * rng.uniform(0.05, 0.5)
    l += (1 - l.sum()) / N; i = np.argmax(l); l[[0, i]] = l[[i, 0]]; return l
best = -1
for st in range(NS):
    r = minimize(lambda z: -((z[:N] - z[N:]) @ (z[:N] - z[N:])), np.r_[rp(), rp()], constraints=cons, method='SLSQP', options={'maxiter': 3000, 'ftol': 1e-15})
    z = r.x
    if all(np.min(np.atleast_1d(c['fun'](z))) >= -1e-9 for c in cons if c['type'] == 'ineq') and abs(z[:N].sum() - 1) < 1e-8 and abs(z[N:].sum() - 1) < 1e-8:
        best = max(best, -r.fun)
print(json.dumps({'n': n, 'eta': eta, 'cell_diam': round(math.sqrt(best / 2), 5)}))
