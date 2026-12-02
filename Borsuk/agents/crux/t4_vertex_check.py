#!/usr/bin/env python3
"""t4_vertex_check.py - type-4 cap rule at the vertex configurations of the defect simplex (numerical, multistart SLSQP).
Vertices: regular unit tetrahedron (r = 3/8) and tetrahedra with five unit edges and one edge of squared length 1 - dmax(r0),
dmax(r0) = (3 - 8 r0)/(4 r0 - 1) (then r = r0).  Cells: cap {z <= C} and the cylinder of q_1 {z >= C, z <= 1/2, Voronoi of q_1},
all inside B(0, sqrt r) cap_j B(q_j, 1).  Usage: t4_vertex_check.py R0 C NSTART"""
import sys, json, numpy as np
from scipy.optimize import minimize
r0, C, NS = float(sys.argv[1]), float(sys.argv[2]), int(sys.argv[3]); rng = np.random.default_rng(1)
def tet(q):  # q: dict of squared edge lengths -> points in R^3 centred at the circumcentre
    D = np.array([[0, q[0], q[1], q[2]], [q[0], 0, q[3], q[4]], [q[1], q[3], 0, q[5]], [q[2], q[4], q[5], 0]], float)
    J = np.eye(4) - 1 / 4; G = -0.5 * J @ D @ J; w, V = np.linalg.eigh(G); X = V[:, 1:] * np.sqrt(np.maximum(w[1:], 0))
    # circumcentre: solve |x - c|^2 equal
    A = 2 * (X[1:] - X[0]); b = np.sum(X[1:] ** 2, 1) - np.sum(X[0] ** 2); c = np.linalg.solve(A, b)
    return X - c
dmax = (3 - 8 * r0) / (4 * r0 - 1)
verts = [('regular', [1.0] * 6)]
for k, name in ((0, 'short q1q2'), (5, 'short q3q4')):
    q = [1.0] * 6; q[k] = 1 - dmax; verts.append((name, q))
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
for name, q in verts:
    X = tet(q); r = float(np.mean(np.sum(X ** 2, 1)))
    print(json.dumps({'r0': r0, 'C': C, 'vertex': name, 'r': round(r, 6), 'cap': round(cell_max(X, r, 'cap'), 5), 'cyl_q1': round(cell_max(X, r, 'cyl'), 5),
                      'cyl_q2': round(cell_max(X[[1, 0, 2, 3]], r, 'cyl'), 5), 'cyl_q3': round(cell_max(X[[2, 0, 1, 3]], r, 'cyl'), 5)}), flush=True)
