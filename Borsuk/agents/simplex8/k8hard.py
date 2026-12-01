#!/usr/bin/env python3
"""simplex8 goal 4: R^n (default 8) with a regular (n-1)-simplex V = {v_1..v_n} (edge 1) in X, diam X = 1.
W = ∩ B(v_j,1); apexes a± (complete V to regular n-simplices).  Completion: X ⊂ B(a+,1) or B(a-,1) => Theorem B.
Hard case: p, q ∈ X with |p - a+| >= 1, |q - a-| >= 1.  Test the 8-cell Voronoi partition of V on the hard case:
maximise |x - y| for x, y in the Voronoi cell of v_1, x, y, p, q ∈ W, pairwise distances <= 1, |p-a+| >= 1, |q-a-| >= 1.
Also: (a) max |x - a+| over x ∈ W with s >= 0 (is the upper half of W inside B(a+,1)?).
Usage: k8hard.py n starts seed"""
import sys, json, math, numpy as np
from scipy.optimize import minimize
n, NS, seed = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]); rng = np.random.default_rng(seed)
# V: regular (n-1)-simplex in the hyperplane x_n = 0 (last coordinate), centred at 0, edge 1
E = np.eye(n) - 1.0 / n; U, s, Vt = np.linalg.svd(E); B = U[:, :n - 1] * s[:n - 1]
B /= np.linalg.norm(B[0] - B[1]); V = np.c_[B, np.zeros(n)]
h = math.sqrt(1 - (V[0] ** 2).sum()); ap = np.r_[np.zeros(n - 1), h]; am = -ap
def inW(i): return {'type': 'ineq', 'fun': lambda z, i=i: 1 - ((z[i * n:(i + 1) * n] - V) ** 2).sum(1)}
# (a)
cons = [inW(0), {'type': 'ineq', 'fun': lambda z: np.atleast_1d(z[n - 1])}]
best = 0
for st in range(NS):
    z0 = rng.normal(size=n) * 0.3; z0[-1] = abs(z0[-1])
    r = minimize(lambda z: -((z - ap) ** 2).sum(), z0, constraints=cons, method='SLSQP', options={'maxiter': 1000, 'ftol': 1e-14})
    if all(np.min(np.atleast_1d(c['fun'](r.x))) >= -1e-9 for c in cons): best = max(best, -r.fun)
print(json.dumps({'n': n, 'h': round(h, 5), 'max |x-a+|^2 over W ∩ {s>=0}': round(best, 6)}))
# hard case: points x (0), y (1), p (2), q (3)
def pt(z, i): return z[i * n:(i + 1) * n]
cons = [inW(i) for i in range(4)]
for i in range(4):
    for j in range(i + 1, 4):
        cons.append({'type': 'ineq', 'fun': lambda z, i=i, j=j: np.atleast_1d(1 - ((pt(z, i) - pt(z, j)) ** 2).sum())})
cons.append({'type': 'ineq', 'fun': lambda z: np.atleast_1d(((pt(z, 2) - ap) ** 2).sum() - 1)})
cons.append({'type': 'ineq', 'fun': lambda z: np.atleast_1d(((pt(z, 3) - am) ** 2).sum() - 1)})
for i in (0, 1):   # Voronoi cell of v_1 (index 0)
    cons.append({'type': 'ineq', 'fun': lambda z, i=i: ((pt(z, i) - V[1:]) ** 2).sum(1) - ((pt(z, i) - V[0]) ** 2).sum()})
best = (0, None)
for st in range(NS):
    z0 = np.r_[V[0] * 0.5 + rng.normal(size=n) * 0.2, V[0] * 0.5 + rng.normal(size=n) * 0.2, rng.normal(size=n) * 0.2 - 0.3 * ap, rng.normal(size=n) * 0.2 + 0.3 * ap]
    r = minimize(lambda z: -((pt(z, 0) - pt(z, 1)) ** 2).sum(), z0, constraints=cons, method='SLSQP', options={'maxiter': 3000, 'ftol': 1e-14})
    if all(np.min(np.atleast_1d(c['fun'](r.x))) >= -1e-8 for c in cons) and -r.fun > best[0]: best = (-r.fun, r.x)
z = best[1]
print(json.dumps({'hard case: max |x-y| in Voronoi cell of v_1': round(math.sqrt(best[0]), 5),
                  'heights x,y,p,q': [round(pt(z, i)[-1], 4) for i in range(4)],
                  'dist to V for x': np.round(np.sqrt(((pt(z, 0) - V) ** 2).sum(1)), 3).tolist(),
                  'dist to V for y': np.round(np.sqrt(((pt(z, 1) - V) ** 2).sum(1)), 3).tolist()}))
