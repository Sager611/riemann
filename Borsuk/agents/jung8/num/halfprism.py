#!/usr/bin/env python3
"""jung8: one-sided prism cell P_1 ∩ W ∩ {s >= s0} with x, y at distance >= rho from a+ (s0 may be negative).
Max |x-y| (multistart SLSQP).  Usage: halfprism.py starts seed s0 rho1 rho2 ..."""
import sys, json, numpy as np
from scipy.optimize import minimize
NS, seed, s0 = int(sys.argv[1]), int(sys.argv[2]), float(sys.argv[3]); rhos = [float(a) for a in sys.argv[4:]]
rng = np.random.default_rng(seed)
def W(m, s): return 1 + 2 * m - m @ m - 2 * s * s
def cell1(m): return m[0] - m[1:]
def da2(m, s): return ((m - 0.125) ** 2).sum() / 2 + (s - 0.75) ** 2
for rho in rhos:
    cons = [{'type': 'eq', 'fun': lambda z: np.r_[z[:8].sum() - 1, z[9:17].sum() - 1]},
            {'type': 'ineq', 'fun': lambda z: np.r_[W(z[:8], z[8]), W(z[9:17], z[17]), cell1(z[:8]), cell1(z[9:17]),
                                                   z[8] - s0, z[17] - s0, da2(z[:8], z[8]) - rho ** 2, da2(z[9:17], z[17]) - rho ** 2]}]
    best = (0, None)
    for st in range(NS):
        def rp():
            m = rng.dirichlet(np.ones(8) * rng.uniform(0.3, 3)); m[0] += rng.uniform(0, 0.5); m /= m.sum()
            i = np.argmax(m); m[[0, i]] = m[[i, 0]]; return m
        z0 = np.r_[rp(), s0 + abs(rng.normal()) * 0.3, rp(), s0 + abs(rng.normal()) * 0.3]
        r = minimize(lambda z: -(((z[:8] - z[9:17]) ** 2).sum() / 2 + (z[8] - z[17]) ** 2), z0, constraints=cons,
                     method='SLSQP', options={'maxiter': 3000, 'ftol': 1e-15})
        z = r.x
        if all(np.min(c['fun'](z)) >= -1e-9 for c in cons if c['type'] == 'ineq') and -r.fun > best[0]: best = (-r.fun, z)
    v, z = best
    print(json.dumps({'s0': s0, 'rho': rho, 'max_dist': round(float(np.sqrt(v)), 6), 's': [round(float(z[8]), 4), round(float(z[17]), 4)],
                      'mu_x': np.round(z[:8], 3).tolist(), 'mu_y': np.round(z[9:17], 3).tolist()}), flush=True)
