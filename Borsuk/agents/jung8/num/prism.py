#!/usr/bin/env python3
"""jung8: prism cell 1 (mu_1 = max mu) inside W.  Max |x-y| for: (T) both s >= 0; (X) s_x >= 0 >= s_y;
(Tdeep) x top, y deep (|y-a+| >= 1); (DD) both deep.  Usage: prism.py starts seed"""
import sys, json, numpy as np
from scipy.optimize import minimize
NS, seed = int(sys.argv[1]), int(sys.argv[2]); rng = np.random.default_rng(seed)
def W(m, s): return 1 + 2 * m - m @ m - 2 * s * s
def cell1(m): return m[0] - m[1:]
def deep(m, s): return np.atleast_1d((m @ m + 2 * s * s - 3 * s + 1) / 2 - 1)
def run(kind):
    cons = [{'type': 'eq', 'fun': lambda z: np.r_[z[:8].sum() - 1, z[9:17].sum() - 1]},
            {'type': 'ineq', 'fun': lambda z: np.r_[W(z[:8], z[8]), W(z[9:17], z[17])]},
            {'type': 'ineq', 'fun': lambda z: np.r_[cell1(z[:8]), cell1(z[9:17])]}]
    if kind == 'T': cons.append({'type': 'ineq', 'fun': lambda z: np.r_[z[8], z[17]]})
    if kind == 'X': cons.append({'type': 'ineq', 'fun': lambda z: np.r_[z[8], -z[17]]})
    if kind == 'Tdeep': cons += [{'type': 'ineq', 'fun': lambda z: np.atleast_1d(z[8])}, {'type': 'ineq', 'fun': lambda z: deep(z[9:17], z[17])}]
    if kind == 'DD': cons.append({'type': 'ineq', 'fun': lambda z: np.r_[deep(z[:8], z[8]), deep(z[9:17], z[17])]})
    best = (0, None)
    for st in range(NS):
        def rp():
            m = rng.dirichlet(np.ones(8)); m[0] += rng.uniform(0, 0.5); m /= m.sum()
            i = np.argmax(m); m[[0, i]] = m[[i, 0]]; return m
        z0 = np.r_[rp(), abs(rng.normal()) * 0.3, rp(), -abs(rng.normal()) * 0.3]
        r = minimize(lambda z: -(((z[:8] - z[9:17]) ** 2).sum() / 2 + (z[8] - z[17]) ** 2), z0, constraints=cons,
                     method='SLSQP', options={'maxiter': 3000, 'ftol': 1e-15})
        z = r.x
        if all(np.min(np.atleast_1d(c['fun'](z))) >= -1e-9 for c in cons if c['type'] == 'ineq') and -r.fun > best[0]: best = (-r.fun, z)
    v, z = best
    return {'kind': kind, 'max_dist2': round(float(v), 7), 'x': [np.round(z[:8], 4).tolist(), round(float(z[8]), 4)],
            'y': [np.round(z[9:17], 4).tolist(), round(float(z[17]), 4)]}
for k in ('T', 'X', 'Tdeep', 'DD'): print(json.dumps(run(k)), flush=True)
