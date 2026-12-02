#!/usr/bin/env python3
"""capscan4.py (agent crux3): best cap rule (deep cap {x4 <= C} + four contact cylinders over the H-Voronoi cells) for
four-contact configurations given by squared edge lengths (q12,q13,q14,q23,q24,q34).  Numerical (multistart SLSQP).
Usage: capscan4.py NS Cmin Cmax nC  q12,q13,q14,q23,q24,q34 [more configs ...]
env MODE=bot (default: deep cap z <= C + cylinders above) | top (top cap z >= C + sectors below);
env ANTI=1: sectors/cylinders are the Voronoi cells of -q_i (centred opposite to the contacts)."""
import os
MODE = os.environ.get('MODE', 'bot'); ANTI = os.environ.get('ANTI', '0') == '1'
import sys, json, numpy as np
from scipy.optimize import minimize
NS = int(sys.argv[1]); Cs = np.linspace(float(sys.argv[2]), float(sys.argv[3]), int(sys.argv[4]))
ZT = float(os.environ.get('ZT', '0.5')); ZB = float(os.environ.get('ZB', '-9'))   # slab ZB <= z <= ZT (constant width: ZB = ZT - 1)
rng = np.random.default_rng(0)
def tet(q):
    D = np.array([[0, q[0], q[1], q[2]], [q[0], 0, q[3], q[4]], [q[1], q[3], 0, q[5]], [q[2], q[4], q[5], 0]], float)
    J = np.eye(4) - 1 / 4; G = -0.5 * J @ D @ J; w, V = np.linalg.eigh(G); X = V[:, 1:] * np.sqrt(np.maximum(w[1:], 0))
    A = 2 * (X[1:] - X[0]); b = np.sum(X[1:] ** 2, 1) - np.sum(X[0] ** 2); c = np.linalg.solve(A, b); return X - c
def celldiam(P, r, C, cell):
    def cp(v):
        out = [r - v @ v] + list(1 - np.sum((P - v) ** 2, 1)) + [v[3] - ZB, ZT - v[3]]
        sg = -1.0 if ANTI else 1.0
        if MODE == 'bot':
            if cell == 'cap': out += [C - v[3]]
            else: out += [v[3] - C, ZT - v[3]] + [sg * (P[cell] - P[j]) @ v for j in range(4) if j != cell]
        else:
            if cell == 'cap': out += [v[3] - C, ZT - v[3]]
            else: out += [C - v[3]] + [sg * (P[cell] - P[j]) @ v for j in range(4) if j != cell]
        return np.array(out)
    cons = [{'type': 'ineq', 'fun': lambda z: np.r_[cp(z[:4]), cp(z[4:])]}]
    best = 0.0
    for _ in range(NS):
        z0 = rng.normal(size=8) * 0.3
        res = minimize(lambda z: -np.sum((z[:4] - z[4:]) ** 2), z0, constraints=cons, method='SLSQP', options={'maxiter': 500, 'ftol': 1e-12})
        if np.min(cons[0]['fun'](res.x)) > -1e-9: best = max(best, -res.fun)
    return float(np.sqrt(best))
for spec in sys.argv[5:]:
    q = [float(v) for v in spec.split(',')]; X = tet(q); r = float(np.mean(np.sum(X ** 2, 1)))
    Aw = np.vstack([X.T, np.ones(4)]); lam = np.linalg.solve(Aw, np.r_[0, 0, 0, 1.0]); P = np.c_[X, np.zeros(4)]
    rows = []
    for C in Cs:
        cap = celldiam(P, r, C, 'cap'); cyl = [celldiam(P, r, C, i) for i in range(4)]
        rows.append((max([cap] + cyl), C, cap, cyl))
    best = min(rows)
    print(json.dumps({'q': q, 'r': round(r, 5), 'lam': np.round(lam, 3).tolist(), 'bestC': round(best[1], 4), 'val': round(best[0], 5),
                      'cap': round(best[2], 5), 'cyl': [round(v, 5) for v in best[3]],
                      'scan': [[round(C, 3), round(v, 4)] for v, C, _, _ in rows]}), flush=True)
