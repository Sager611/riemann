#!/usr/bin/env python3
"""conescan4.py (agent crux3): 5-cone partitions of the four-contact outer body Omega (contacts + frame z <= ZT, optional ZB).
Cells: C_k = {x : <x - a, u_k - u_j> >= 0 for all j}, apex a = a4*e4, u_0 = SIGN0*e4 (bottom if -1, top if +1),
u_k = cos(phi)*(SG*qhat_k) + sin(phi)*(-SIGN0)*e4 ... (k = 1..4).  Numerical (multistart SLSQP).
Usage: conescan4.py NS SIGN0 SG a4list philist(deg) q12,...,q34 ..."""
import sys, os, json, itertools, numpy as np
from scipy.optimize import minimize
NS = int(sys.argv[1]); S0 = float(sys.argv[2]); SG = float(sys.argv[3])
A4 = [float(v) for v in sys.argv[4].split(',')]; PHI = [float(v) for v in sys.argv[5].split(',')]
ZT = float(os.environ.get('ZT', '0.5')); ZB = float(os.environ.get('ZB', '-9')); rng = np.random.default_rng(0)
def tet(q):
    D = np.array([[0, q[0], q[1], q[2]], [q[0], 0, q[3], q[4]], [q[1], q[3], 0, q[5]], [q[2], q[4], q[5], 0]], float)
    J = np.eye(4) - 1 / 4; G = -0.5 * J @ D @ J; w, V = np.linalg.eigh(G); X = V[:, 1:] * np.sqrt(np.maximum(w[1:], 0))
    A = 2 * (X[1:] - X[0]); b = np.sum(X[1:] ** 2, 1) - np.sum(X[0] ** 2); c = np.linalg.solve(A, b); return X - c
def celldiam(P, r, U, a, k):
    def cp(v):
        return np.r_[r - v @ v, 1 - np.sum((P - v) ** 2, 1), v[3] - ZB, ZT - v[3], [(v - a) @ (U[k] - U[j]) for j in range(5) if j != k]]
    cons = [{'type': 'ineq', 'fun': lambda z: np.r_[cp(z[:4]), cp(z[4:])]}]
    best = 0.0
    for _ in range(NS):
        z0 = rng.normal(size=8) * 0.3
        res = minimize(lambda z: -np.sum((z[:4] - z[4:]) ** 2), z0, constraints=cons, method='SLSQP', options={'maxiter': 500, 'ftol': 1e-12})
        if np.min(cons[0]['fun'](res.x)) > -1e-9: best = max(best, -res.fun)
    return float(np.sqrt(best))
for spec in sys.argv[6:]:
    q = [float(v) for v in spec.split(',')]; X = tet(q); r = float(np.mean(np.sum(X ** 2, 1))); P = np.c_[X, np.zeros(4)]
    qh = X / np.linalg.norm(X, axis=1, keepdims=True)
    best = None
    for a4, ph in itertools.product(A4, PHI):
        p = np.radians(ph); e4 = np.array([0, 0, 0, 1.0])
        U = [S0 * e4] + [np.r_[np.cos(p) * SG * qh[k], 0] + np.sin(p) * (-S0) * e4 for k in range(4)]
        U = np.array(U); a = a4 * e4
        vals = [celldiam(P, r, U, a, k) for k in range(5)]
        row = (max(vals), a4, ph, vals)
        print(json.dumps({'r': round(r, 4), 'a4': a4, 'phi': ph, 'max': round(row[0], 5), 'cells': [round(v, 4) for v in vals]}), flush=True)
        if best is None or row < best: best = row
    print('BEST', json.dumps({'q': q, 'r': round(r, 5), 'a4': best[1], 'phi': best[2], 'max': round(best[0], 5), 'cells': [round(v, 4) for v in best[3]]}), flush=True)
