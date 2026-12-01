#!/usr/bin/env python3
"""Regular-simplex case in R^n: if a diameter-1 set K contains a unit regular n-simplex, its circumradius^2 is Jung's maximum
n/(2(n+1)), the circumcentre is the simplex centre, and K lies in Omega = B(0, R) cap_j B(v_j, 1).  Cells: nearest simplex vertex.
Numerical max diameter of cell_1 cap Omega (multistart SLSQP; max of a convex function is attained at extreme points).
Usage: simplex_cells.py n STARTS SEED"""
import sys, json, numpy as np
from scipy.optimize import minimize
n, NS, seed = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3])
rng = np.random.default_rng(seed)
E = np.eye(n + 1) - 1.0 / (n + 1); U, s, Vt = np.linalg.svd(E); V = U[:, :n] * s[:n]
V /= np.linalg.norm(V[0] - V[1])          # unit edge
R2 = float((V[0] ** 2).sum()); assert abs(R2 - n / (2 * (n + 1))) < 1e-12
def cons_for(k):
    sl = slice(k * n, k * n + n)
    return [{'type': 'ineq', 'fun': lambda z, sl=sl: R2 - z[sl] @ z[sl]},
            {'type': 'ineq', 'fun': lambda z, sl=sl: 1 - ((z[sl] - V) ** 2).sum(1)},
            {'type': 'ineq', 'fun': lambda z, sl=sl: (V[0] - V[1:]) @ z[sl]}]
cons = cons_for(0) + cons_for(1)
best = (-1, None)
for st in range(NS):
    z0 = np.r_[V[0] * rng.uniform(-0.5, 1) + 0.3 * rng.normal(size=n), V[0] * rng.uniform(-0.5, 1) + 0.3 * rng.normal(size=n)]
    res = minimize(lambda z: -((z[:n] - z[n:]) ** 2).sum(), z0, constraints=cons, method='SLSQP', options={'maxiter': 2000, 'ftol': 1e-14})
    z = res.x; ok = all(np.min(np.atleast_1d(c['fun'](z))) >= -1e-9 for c in cons)
    if ok and -res.fun > best[0]: best = (-res.fun, z.copy())
x, y = best[1][:n], best[1][n:]
print(json.dumps({'n': n, 'R2': round(R2, 6), 'max_cell_diam': round(float(np.sqrt(best[0])), 6),
                  'x_dist_to_vertices': [round(float(t), 4) for t in np.linalg.norm(x - V, axis=1)],
                  'y_dist_to_vertices': [round(float(t), 4) for t in np.linalg.norm(y - V, axis=1)],
                  'x_norm2': round(float(x @ x), 4), 'y_norm2': round(float(y @ y), 4)}))
