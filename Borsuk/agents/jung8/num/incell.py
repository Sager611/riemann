#!/usr/bin/env python3
"""jung8: in-cell unit cliques (pairwise distance <= 1 imposed).  Max over q points in P_1 ∩ W (mu_1 = max mu) of the min pairwise distance (SLSQP with slack).
If >= 1: an in-cell unit q-clique exists (then also exactly 1 by shrinking).  Also report heights and lists.
Usage: incell.py q starts seed"""
import sys, json, numpy as np
from scipy.optimize import minimize
q, NS, seed = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]); rng = np.random.default_rng(seed)
def W(m, s): return 1 + 2 * m - m @ m - 2 * s * s
def unpack(z): return [(z[9 * i:9 * i + 8], z[9 * i + 8]) for i in range(q)], z[-1]
def cons_f(z):
    P, r = unpack(z); out = []
    for m, s in P: out += list(W(m, s)); out += list(m[0] - m[1:])
    for i in range(q):
        for j in range(i + 1, q):
            (m1, s1), (m2, s2) = P[i], P[j]
            d2 = ((m1 - m2) ** 2).sum() / 2 + (s1 - s2) ** 2
            out.append(d2 - r); out.append(1.0 - d2)            # pairwise <= 1 (diameter)
    return np.array(out)
def eq_f(z):
    P, r = unpack(z); return np.array([m.sum() - 1 for m, s in P])
best = (0, None)
for st in range(NS):
    z0 = []
    for i in range(q):
        m = rng.dirichlet(np.ones(8) * rng.uniform(0.3, 3)); m[0] += rng.uniform(0, 0.5); m /= m.sum(); k = np.argmax(m); m[[0, k]] = m[[k, 0]]
        z0 += list(m) + [rng.uniform(-0.6, 0.6)]
    z0 = np.array(z0 + [0.5])
    r = minimize(lambda z: -z[-1], z0, constraints=[{'type': 'ineq', 'fun': cons_f}, {'type': 'eq', 'fun': eq_f}], method='SLSQP',
                 options={'maxiter': 4000, 'ftol': 1e-14})
    z = r.x
    if np.min(cons_f(z)) >= -1e-9 and np.max(np.abs(eq_f(z))) < 1e-9 and z[-1] > best[0]: best = (z[-1], z)
v, z = best
P, _ = unpack(z)
def dv(m, s): return np.sqrt((m @ m - 2 * m + 1) / 2 + s * s)
print(json.dumps({'q': q, 'max_min_dist': round(float(np.sqrt(v)), 6), 'heights': [round(float(s), 4) for m, s in P],
                  'adjacent_to_V(dist>0.9999)': [[k + 1 for k in range(8) if dv(m, s)[k] > 0.9999] for m, s in P]}))
