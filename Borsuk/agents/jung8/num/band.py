#!/usr/bin/env python3
"""jung8: middle band of prism cell 1: B1 = {x in W : mu_1 = max mu, |s| <= (2/3) mu_1}.  Max |x-y| over B1 x B1.
Also: top-band part (0 <= s) vs bottom-band part (s <= 0) separately.  Usage: band.py starts seed"""
import sys, json, numpy as np
from scipy.optimize import minimize
NS, seed = int(sys.argv[1]), int(sys.argv[2]); rng = np.random.default_rng(seed)
def W(m, s): return 1 + 2 * m - m @ m - 2 * s * s
def cell1(m): return m[0] - m[1:]
def band(m, s): return np.r_[(2 / 3) * m[0] - s, (2 / 3) * m[0] + s]
def run(sign_x, sign_y):
    cons = [{'type': 'eq', 'fun': lambda z: np.r_[z[:8].sum() - 1, z[9:17].sum() - 1]},
            {'type': 'ineq', 'fun': lambda z: np.r_[W(z[:8], z[8]), W(z[9:17], z[17])]},
            {'type': 'ineq', 'fun': lambda z: np.r_[cell1(z[:8]), cell1(z[9:17])]},
            {'type': 'ineq', 'fun': lambda z: np.r_[band(z[:8], z[8]), band(z[9:17], z[17])]}]
    if sign_x: cons.append({'type': 'ineq', 'fun': lambda z: np.atleast_1d(sign_x * z[8])})
    if sign_y: cons.append({'type': 'ineq', 'fun': lambda z: np.atleast_1d(sign_y * z[17])})
    best = (0, None)
    for st in range(NS):
        def rp():
            m = rng.dirichlet(np.ones(8)); m[0] += rng.uniform(0, 0.5); m /= m.sum()
            i = np.argmax(m); m[[0, i]] = m[[i, 0]]; return m
        z0 = np.r_[rp(), rng.normal() * 0.2, rp(), rng.normal() * 0.2]
        r = minimize(lambda z: -(((z[:8] - z[9:17]) ** 2).sum() / 2 + (z[8] - z[17]) ** 2), z0, constraints=cons,
                     method='SLSQP', options={'maxiter': 3000, 'ftol': 1e-15})
        z = r.x
        if all(np.min(np.atleast_1d(c['fun'](z))) >= -1e-9 for c in cons if c['type'] == 'ineq') and -r.fun > best[0]: best = (-r.fun, z)
    v, z = best
    return {'signs': [sign_x, sign_y], 'max_dist2': round(float(v), 7), 'x': [np.round(z[:8], 4).tolist(), round(float(z[8]), 4)],
            'y': [np.round(z[9:17], 4).tolist(), round(float(z[17]), 4)]}
for sx, sy in ((1, -1), (1, 1), (-1, -1), (0, 0)): print(json.dumps(run(sx, sy)), flush=True)
