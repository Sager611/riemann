#!/usr/bin/env python3
"""t4_vertex_opt.py - optimise per-vertex rule parameters (cap level C, power weight W of the short-edge endpoints) for the
type-4 cap rule at the short-edge vertex of the defect simplex (five unit edges, one squared edge 1 - D, D = d4(r0)).
Cells: CAP {z <= C}, CYL_i {z >= C, z <= 1/2, power cell of q_i with weights w = (W, W, 0, 0)} inside B(0,sqrt r) cap B(q_j,1).
Usage: t4_vertex_opt.py R0 NSTART"""
import sys, json, numpy as np
from scipy.optimize import minimize
r0, NS = float(sys.argv[1]), int(sys.argv[2]); rng = np.random.default_rng(3)
PR = [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)]
def tet(q):
    D = np.zeros((4, 4))
    for k, (a, b) in enumerate(PR): D[a, b] = D[b, a] = q[k]
    J = np.eye(4) - 1 / 4; G = -0.5 * J @ D @ J; w, V = np.linalg.eigh(G); X = V[:, 1:] * np.sqrt(np.maximum(w[1:], 0))
    A = 2 * (X[1:] - X[0]); b = np.sum(X[1:] ** 2, 1) - np.sum(X[0] ** 2); c = np.linalg.solve(A, b)
    return X - c
Dm = (3 - 8 * r0) / (4 * r0 - 1); q = [1.0] * 6; q[0] = 1 - Dm; X = tet(q); r = float(np.mean(np.sum(X ** 2, 1))); P = np.c_[X, np.zeros(4)]
def cell_max(C, w, kind, i=0, ns=NS):
    def cons_pt(v):
        out = [r - v @ v] + list(1 - np.sum((P - v) ** 2, 1))
        if kind == 'cap': out += [C - v[3]]
        else: out += [v[3] - C, 0.5 - v[3]] + [(P[i] - P[j]) @ v - (w[j] - w[i]) / 2 for j in range(4) if j != i]
        return np.array(out)
    cons = [{'type': 'ineq', 'fun': lambda z: np.r_[cons_pt(z[:4]), cons_pt(z[4:])]}]
    best = 0
    for _ in range(ns):
        z0 = np.r_[rng.normal(size=4) * 0.3, rng.normal(size=4) * 0.3]
        res = minimize(lambda z: -np.sum((z[:4] - z[4:]) ** 2), z0, constraints=cons, method='SLSQP', options={'maxiter': 400, 'ftol': 1e-12})
        if np.min(cons[0]['fun'](res.x)) > -1e-9: best = max(best, -res.fun)
    return np.sqrt(best)
def f(p, ns=NS):
    C, W = p; w = np.array([W, W, 0.0, 0.0])
    return max([cell_max(C, w, 'cap', ns=ns)] + [cell_max(C, w, 'cyl', i, ns=ns) for i in (0, 2)])
print(json.dumps({'r0': r0, 'D': Dm, 'r': r, 'base(C=-0.22,W=0)': round(f((-0.22, 0.0)), 5)}), flush=True)
best = (9, None)
for C in (-0.18, -0.22, -0.26, -0.30):
    for W in (-0.1, 0.0, 0.1, 0.2):
        v = f((C, W), ns=max(6, NS // 2))
        if v < best[0]: best = (v, (C, W))
res = minimize(lambda p: f(p, ns=max(6, NS // 2)), np.array(best[1]), method='Nelder-Mead', options={'maxfev': 60, 'xatol': 1e-3, 'fatol': 1e-4})
print(json.dumps({'r0': r0, 'grid_best': [round(best[0], 5), best[1]], 'opt': [round(f(res.x), 5), np.round(res.x, 4).tolist()]}))
