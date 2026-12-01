#!/usr/bin/env python3
"""simplex8 goal 4: near-Jung outer bodies in R^n.  Contact simplex p_0..p_n on the sphere |p - c| = r (c = 0), all edges <= 1
(random perturbation of the regular unit simplex, then rescaled so that max edge = 1).  Outer body
Omega' = B(0, r) ∩ ⋂ B(p_j, 1); cells = nearest contact point.  Max diameter of each cell ∩ Omega' (multistart SLSQP).
Usage: nearjung.py n eps trials starts seed"""
import sys, json, math, numpy as np
from scipy.optimize import minimize
n, eps, T, NS, seed = int(sys.argv[1]), float(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5])
rng = np.random.default_rng(seed)
E = np.eye(n + 1) - 1.0 / (n + 1); U, s, Vt = np.linalg.svd(E); P0 = U[:, :n] * s[:n]; P0 /= np.linalg.norm(P0[0] - P0[1])
R0 = np.linalg.norm(P0[0])
out = []
for tr in range(T):
    P = P0 + rng.normal(size=P0.shape) * eps
    P /= np.linalg.norm(P, axis=1, keepdims=True)                    # on the unit sphere
    D = np.sqrt(((P[:, None] - P[None]) ** 2).sum(-1)); P /= D.max(); r = np.linalg.norm(P[0])   # max edge 1
    # check 0 in conv hull roughly (should hold for small eps)
    worst = 0; arg = None
    for i in range(n + 1):
        def cc(off, i=i):
            sl = slice(off, off + n)
            return [{'type': 'ineq', 'fun': lambda z, sl=sl: r * r - z[sl] @ z[sl]},
                    {'type': 'ineq', 'fun': lambda z, sl=sl: 1 - ((z[sl] - P) ** 2).sum(1)},
                    {'type': 'ineq', 'fun': lambda z, sl=sl, i=i: ((z[sl] - P) ** 2).sum(1) - ((z[sl] - P[i]) ** 2).sum()}]
        cons = cc(0) + cc(n)
        for st in range(NS):
            z0 = np.r_[P[i] * rng.uniform(0, 1) + rng.normal(size=n) * 0.2, P[i] * rng.uniform(-0.5, 1) + rng.normal(size=n) * 0.2]
            res = minimize(lambda z: -((z[:n] - z[n:]) ** 2).sum(), z0, constraints=cons, method='SLSQP', options={'maxiter': 2000, 'ftol': 1e-14})
            z = res.x
            if all(np.min(np.atleast_1d(c['fun'](z))) >= -1e-9 for c in cons) and -res.fun > worst: worst = -res.fun; arg = i
    edges = D[np.triu_indices(n + 1, 1)] / D.max()
    out.append({'r/R0': round(r / R0, 6), 'min_edge': round(float(edges.min()), 4), 'max_cell_diam': round(math.sqrt(worst), 5), 'cell': arg})
    print(json.dumps(out[-1]), flush=True)
