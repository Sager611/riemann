#!/usr/bin/env python3
"""jung8: min |p - q| over p in D-(sig) = {W, |p-a+| >= 1, s <= -sig} and q in D+(sig) = {W, |q-a-| >= 1, s >= sig}.
If > 1 for sig = 87/800, no diameter-1 set contains both (then Theorem H' kills the whole K8 family).
Usage: dd.py starts seed sig ..."""
import sys, json, numpy as np
from scipy.optimize import minimize
NS, seed = int(sys.argv[1]), int(sys.argv[2]); sigs = [float(a) for a in sys.argv[3:]]; rng = np.random.default_rng(seed)
def W(m, s): return 1 + 2 * m - m @ m - 2 * s * s
def dap(m, s): return (m @ m + 2 * s * s - 3 * s + 1) / 2     # |x - a+|^2
def dam(m, s): return (m @ m + 2 * s * s + 3 * s + 1) / 2     # |x - a-|^2
for sig in sigs:
    def g(z):
        m1, s1, m2, s2 = z[:8], z[8], z[9:17], z[17]
        return np.r_[W(m1, s1), W(m2, s2), dap(m1, s1) - 1, -s1 - sig, dam(m2, s2) - 1, s2 - sig]
    cons = [{'type': 'eq', 'fun': lambda z: np.r_[z[:8].sum() - 1, z[9:17].sum() - 1]}, {'type': 'ineq', 'fun': g}]
    best = (9, None)
    for st in range(NS):
        m1 = rng.dirichlet(np.ones(8) * rng.uniform(0.2, 3)); m2 = rng.dirichlet(np.ones(8) * rng.uniform(0.2, 3))
        z0 = np.r_[m1, -rng.uniform(sig, 0.7), m2, rng.uniform(sig, 0.7)]
        r = minimize(lambda z: ((z[:8] - z[9:17]) ** 2).sum() / 2 + (z[8] - z[17]) ** 2, z0, constraints=cons, method='SLSQP',
                     options={'maxiter': 3000, 'ftol': 1e-15})
        z = r.x
        if np.min(g(z)) >= -1e-9 and r.fun < best[0]: best = (r.fun, z)
    v, z = best
    print(json.dumps({'sigma': sig, 'min_dist': round(float(np.sqrt(v)), 6), 's_p': round(float(z[8]), 4), 's_q': round(float(z[17]), 4),
                      'mu_p': np.round(z[:8], 3).tolist(), 'mu_q': np.round(z[9:17], 3).tolist()}), flush=True)
