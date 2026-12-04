#!/usr/bin/env python3
"""jung8 K8-straddling numerics.  Coordinates x = (mu in R^8, sum 1; s).  |x-y|^2 = |mu-mu'|^2/2 + (s-s')^2.
W: |mu|^2 + 2 s^2 <= 1 + 2 min mu.   |x-a+|^2 = (|mu|^2 + 2s^2 - 3s + 1)/2,  |x-a-|^2 = (|mu|^2 + 2s^2 + 3s + 1)/2.
a+-cell (Voronoi of V u {a+}): (3/2) s >= max mu.   Tasks:
 A: max |x-y|, x,y in W, both 'deep' (|.-a+| >= 1).
 B: max |x-y|, x deep, y in a+-cell (and in W).
 C: max |x-y|, x in a+-cell, y in a+-cell.  (sanity: Theorem A(8) gives <= 1)
Usage: deep.py starts seed"""
import sys, json, numpy as np
from scipy.optimize import minimize
NS, seed = int(sys.argv[1]), int(sys.argv[2]); rng = np.random.default_rng(seed)
def unpack(z): return z[:8], z[8], z[9:17], z[17]
def d2(m1, s1, m2, s2): return ((m1 - m2) ** 2).sum() / 2 + (s1 - s2) ** 2
def W(m, s): return np.r_[1 + 2 * m - m @ m - 2 * s * s]          # >= 0 componentwise (min over j)
def deep(m, s): return np.atleast_1d((m @ m + 2 * s * s - 3 * s + 1) / 2 - 1)   # >= 0
def cellp(m, s): return 1.5 * s - m                                   # >= 0 componentwise
def task(kind):
    cons = [{'type': 'eq', 'fun': lambda z: np.r_[z[:8].sum() - 1, z[9:17].sum() - 1]},
            {'type': 'ineq', 'fun': lambda z: np.r_[W(z[:8], z[8]), W(z[9:17], z[17])]}]
    if kind == 'A': cons.append({'type': 'ineq', 'fun': lambda z: np.r_[deep(z[:8], z[8]), deep(z[9:17], z[17])]})
    if kind == 'B': cons += [{'type': 'ineq', 'fun': lambda z: deep(z[:8], z[8])}, {'type': 'ineq', 'fun': lambda z: cellp(z[9:17], z[17])}]
    if kind == 'C': cons.append({'type': 'ineq', 'fun': lambda z: np.r_[cellp(z[:8], z[8]), cellp(z[9:17], z[17])]})
    best = (0, None)
    for st in range(NS):
        m1 = rng.dirichlet(np.ones(8)) + rng.normal(size=8) * 0.2; m1 += (1 - m1.sum()) / 8
        m2 = rng.dirichlet(np.ones(8)) + rng.normal(size=8) * 0.2; m2 += (1 - m2.sum()) / 8
        z0 = np.r_[m1, -abs(rng.normal()) * 0.4, m2, rng.normal() * 0.4]
        r = minimize(lambda z: -d2(*unpack(z)), z0, constraints=cons, method='SLSQP', options={'maxiter': 3000, 'ftol': 1e-14})
        z = r.x
        ok = all(np.min(np.atleast_1d(c['fun'](z))) >= -1e-9 for c in cons if c['type'] == 'ineq')
        if ok and -r.fun > best[0]: best = (-r.fun, z)
    v, z = best
    m1, s1, m2, s2 = unpack(z)
    return {'task': kind, 'max_dist': round(float(np.sqrt(v)), 6), 'x': {'mu': np.round(m1, 4).tolist(), 's': round(float(s1), 4)},
            'y': {'mu': np.round(m2, 4).tolist(), 's': round(float(s2), 4)}}
for k in ('A', 'B', 'C'): print(json.dumps(task(k)), flush=True)
