#!/usr/bin/env python3
"""jung8: diameter of the cap W ∩ {s >= tau} (multistart SLSQP).  Usage: cap.py starts seed tau1 tau2 ..."""
import sys, json, numpy as np
from scipy.optimize import minimize
NS, seed = int(sys.argv[1]), int(sys.argv[2]); taus = [float(a) for a in sys.argv[3:]]; rng = np.random.default_rng(seed)
def W(m, s): return 1 + 2 * m - m @ m - 2 * s * s
for tau in taus:
    cons = [{'type': 'eq', 'fun': lambda z: np.r_[z[:8].sum() - 1, z[9:17].sum() - 1]},
            {'type': 'ineq', 'fun': lambda z: np.r_[W(z[:8], z[8]), W(z[9:17], z[17]), z[8] - tau, z[17] - tau]}]
    best = (0, None)
    for st in range(NS):
        def rp():
            return rng.dirichlet(np.ones(8) * rng.uniform(0.2, 3))
        z0 = np.r_[rp(), tau + abs(rng.normal()) * 0.2, rp(), tau + abs(rng.normal()) * 0.2]
        r = minimize(lambda z: -(((z[:8] - z[9:17]) ** 2).sum() / 2 + (z[8] - z[17]) ** 2), z0, constraints=cons,
                     method='SLSQP', options={'maxiter': 3000, 'ftol': 1e-15})
        z = r.x
        if all(np.min(c['fun'](z)) >= -1e-9 for c in cons if c['type'] == 'ineq') and -r.fun > best[0]: best = (-r.fun, z)
    v, z = best
    print(json.dumps({'tau': tau, 'diam': round(float(np.sqrt(v)), 6), 's': [round(float(z[8]), 4), round(float(z[17]), 4)],
                      'mu_x': np.round(z[:8], 4).tolist(), 'mu_y': np.round(z[9:17], 4).tolist()}), flush=True)
