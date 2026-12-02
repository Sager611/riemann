#!/usr/bin/env python3
"""Contacts-only cap rule on the limit body Omega_4(Q) = B(0, sqrt(3/8)) cap_i B(q_i, 1) (regular unit tetrahedron Q in
x4 = 0): part 5 = {x4 <= C}, parts i = {x4 >= C} cap {y : <y, q_i - q_j> >= 0 for all j} (Voronoi sector of q_i in the
hyperplane).  Diameter of each part by multistart SLSQP (numerical).  Usage: limcap.py C1,C2,... NSTART"""
import sys, json, numpy as np
from scipy.optimize import minimize
Cs = [float(c) for c in sys.argv[1].split(',')]; NS = int(sys.argv[2]); rng = np.random.default_rng(1)
T = np.array([[1, 1, 1], [1, -1, -1], [-1, 1, -1], [-1, -1, 1]], float) / np.sqrt(8)
Q = np.c_[T, np.zeros(4)]; r = 3 / 8
def body(x): return np.r_[r - x @ x, 1 - ((Q - x) ** 2).sum(1)]
def part(x, k, C):
    if k == 5: return np.r_[body(x), C - x[3]]
    i = k - 1; return np.r_[body(x), x[3] - C, [(Q[i] - Q[j]) @ x for j in range(4) if j != i]]
def diam(k, C):
    best = 0
    for s in range(NS):
        z0 = rng.normal(size=8) * 0.3
        cons = [{'type': 'ineq', 'fun': lambda z: np.r_[part(z[:4], k, C), part(z[4:], k, C)]}]
        res = minimize(lambda z: -((z[:4] - z[4:]) ** 2).sum(), z0, constraints=cons, method='SLSQP', options={'maxiter': 500, 'ftol': 1e-13})
        if min(part(res.x[:4], k, C).min(), part(res.x[4:], k, C).min()) > -1e-9: best = max(best, np.sqrt(-res.fun))
    return best
for C in Cs:
    d5 = diam(5, C); d1 = diam(1, C)
    print(json.dumps({'C': C, 'cap5': round(d5, 5), 'cyl1': round(d1, 5), 'max': round(max(d5, d1), 5)}), flush=True)
