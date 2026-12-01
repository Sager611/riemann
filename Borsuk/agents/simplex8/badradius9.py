#!/usr/bin/env python3
"""simplex8: R^9, estimate the bad radius around a critical point p (two-level, k = 6 or 5 or 4 or 7):
maximise |x - p| (Euclidean) subject to x in cell C_0 ∩ Omega_9 and |x - y| >= 1 for some y in the cell
(joint optimisation over (x, y), multistart from p and its partner).  Usage: badradius9.py k starts"""
import sys, math, itertools, json, numpy as np
from scipy.optimize import minimize
k = int(sys.argv[1]); NS = int(sys.argv[2]); N = 10; rng = np.random.default_rng(5)
SR = {}
for kk in range(1, N):
    a = (N - kk) ** 2 / kk + (N - kk); b = 2 * (N - kk) / kk + 2; c = 1 / kk - 1
    r = (-b + math.sqrt(b * b - 4 * a * c)) / (2 * a); SR[kk] = ((1 + (N - kk) * r) / kk, r)
def tl(S, kk): s, r = SR[kk]; l = np.full(N, -r); l[list(S)] = s; return l
p = tl(range(k), k)                        # S = {0..k-1}
q = tl([0] + list(range(k, N)), N + 1 - k)  # partner T = {0} ∪ S^c
def cell(off):
    sl = slice(off, off + N)
    return [{'type': 'eq', 'fun': lambda z, sl=sl: z[sl].sum() - 1.0}, {'type': 'ineq', 'fun': lambda z, sl=sl: z[sl][0] - z[sl][1:]},
            {'type': 'ineq', 'fun': lambda z, sl=sl: 1 + 2 * z[sl] - z[sl] @ z[sl]}, {'type': 'ineq', 'fun': lambda z, sl=sl: np.atleast_1d(1 - z[sl] @ z[sl])}]
cons = cell(0) + cell(N) + [{'type': 'ineq', 'fun': lambda z: np.atleast_1d((z[:N] - z[N:]) @ (z[:N] - z[N:]) - 2.0)}]
best = 0; arg = None
for st in range(NS):
    z0 = np.r_[p + rng.normal(size=N) * 0.03, q + rng.normal(size=N) * 0.03]
    z0[:N] += (1 - z0[:N].sum()) / N; z0[N:] += (1 - z0[N:].sum()) / N
    r = minimize(lambda z: -((z[:N] - p) @ (z[:N] - p)), z0, constraints=cons, method='SLSQP', options={'maxiter': 1000, 'ftol': 1e-13})
    z = r.x
    if all(np.min(np.atleast_1d(c['fun'](z))) >= -1e-8 for c in cons if c['type'] == 'ineq') and abs(z[:N].sum() - 1) < 1e-8:
        dE = math.sqrt((z[:N] - p) @ (z[:N] - p) / 2)
        if dE > best and dE < 0.5: best = dE; arg = z
x = arg[:N]; y = arg[N:]
print(json.dumps({'k': k, 'bad_radius_euclid_est': round(best, 4), 'x': np.round(x, 4).tolist(), '|x-y|': round(math.sqrt((x - y) @ (x - y) / 2), 5),
                  'nearest_two_level_to_x': None}))
