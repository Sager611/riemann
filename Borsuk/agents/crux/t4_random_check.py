#!/usr/bin/env python3
"""t4_random_check.py - independent numerical check of the type-4 cap rule on random configurations of the defect simplex
conv{0, DMAX e_k} (4D coordinates, multistart SLSQP; not part of the certificate).  Usage: R0 DMAX C NCONF NSTART SEED"""
import sys, json, numpy as np
from scipy.optimize import minimize
r0, DMAX, C, NC, NS, seed = float(sys.argv[1]), float(sys.argv[2]), float(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5]), int(sys.argv[6])
rng = np.random.default_rng(seed); PR = [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)]
def tet(q):
    D = np.zeros((4, 4))
    for k, (a, b) in enumerate(PR): D[a, b] = D[b, a] = q[k]
    J = np.eye(4) - 1 / 4; G = -0.5 * J @ D @ J; w, V = np.linalg.eigh(G); X = V[:, 1:] * np.sqrt(np.maximum(w[1:], 0))
    A = 2 * (X[1:] - X[0]); b = np.sum(X[1:] ** 2, 1) - np.sum(X[0] ** 2); c = np.linalg.solve(A, b)
    return X - c
def cell_max(X, r, kind):
    P = np.c_[X, np.zeros(4)]
    def cons_pt(v):
        out = [r - v @ v] + list(1 - np.sum((P - v) ** 2, 1))
        if kind == 'cap': out += [C - v[3]]
        else: out += [v[3] - C, 0.5 - v[3]] + [(P[0] - P[j]) @ v for j in (1, 2, 3)]
        return np.array(out)
    cons = [{'type': 'ineq', 'fun': lambda z: np.r_[cons_pt(z[:4]), cons_pt(z[4:])]}]
    best = 0
    for _ in range(NS):
        z0 = np.r_[rng.normal(size=4) * 0.3, rng.normal(size=4) * 0.3]
        res = minimize(lambda z: -np.sum((z[:4] - z[4:]) ** 2), z0, constraints=cons, method='SLSQP', options={'maxiter': 500, 'ftol': 1e-13})
        if np.min(cons[0]['fun'](res.x)) > -1e-9: best = max(best, -res.fun)
    return np.sqrt(best)
worst = (0, None)
for i in range(NC):
    mu = rng.exponential(size=7) * (rng.uniform(size=7) < 0.5); mu = mu / mu.sum() if mu.sum() > 0 else np.eye(7)[0]
    s = np.zeros(6)
    for k in range(6): s[k] = mu[k + 1] * DMAX
    q = 1 - s; X = tet(q); r = float(np.mean(np.sum(X ** 2, 1)))
    vals = [cell_max(X, r, 'cap')] + [cell_max(X[[i, *[j for j in range(4) if j != i]]], r, 'cyl') for i in range(4)]
    m = max(vals)
    if m > worst[0]: worst = (m, s.round(5).tolist(), round(r, 5))
    print(json.dumps({'i': i, 'r': round(r, 5), 'max_cell': round(m, 5)}), flush=True)
print(json.dumps({'worst': worst}))
