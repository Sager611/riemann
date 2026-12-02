#!/usr/bin/env python3
"""dich38.py (agent ub38): can rules A (aligned pole fan v_0 = +n) and A' (v_0 = -n) fail on the same diameter-1 set?
Searches a, b in one lower cell of fan(+n), |a - b| >= 1; c, d in one upper cell of fan(-n), |c - d| >= 1; all in Omega
(ball, contacts); minimises t = max cross distance^2 - 1 (SLSQP, many starts). min t > 0 for all cell pairs => no admissible set
defeats both fans (numerical). Usage: dich38.py MODE r NSTART"""
import sys, itertools, numpy as np
from scipy.optimize import minimize
sys.path.insert(0, __file__.rsplit('/', 1)[0])
from geo38 import reg_tet, short_vertex
mode, r, NST = sys.argv[1], float(sys.argv[2]), int(sys.argv[3])
P = reg_tet(r) if mode == 'reg' else short_vertex(r); n = np.array([0, 0, 0, 1.0])
T = np.array([[1, 1, 1], [1, -1, -1], [-1, 1, -1], [-1, -1, 1]], float) / np.sqrt(3)
Ph = P[:, :3] / np.linalg.norm(P[:, :3], axis=1, keepdims=True)
U, S, Vt = np.linalg.svd(Ph.T @ T); Ga = U @ Vt
if np.linalg.det(Ga) < 0: U[:, -1] *= -1; Ga = U @ Vt
t = (Ga @ T.T).T
def fan(s): return np.vstack([s * n, np.hstack([np.sqrt(15) / 4 * t, -s / 4 * np.ones((4, 1))])])
VA, VB = fan(1.0), fan(-1.0)
rng = np.random.default_rng(3)
def omega_cons(i):
    cs = [{'type': 'ineq', 'fun': (lambda z, i=i: r - (z[4 * i:4 * i + 4] ** 2).sum())}]
    for p in P: cs.append({'type': 'ineq', 'fun': (lambda z, i=i, p=p: 1 - ((z[4 * i:4 * i + 4] - p) ** 2).sum())})
    return cs
def cell_cons(i, V, k):
    return [{'type': 'ineq', 'fun': (lambda z, i=i, j=j: z[4 * i:4 * i + 4] @ (V[k] - V[j]))} for j in range(5) if j != k]
best = {}
for ka in range(1, 5):
    for kb in range(1, 5):
        cs = []
        for i in range(4): cs += omega_cons(i)
        cs += cell_cons(0, VA, ka) + cell_cons(1, VA, ka) + cell_cons(2, VB, kb) + cell_cons(3, VB, kb)
        cs.append({'type': 'ineq', 'fun': lambda z: ((z[0:4] - z[4:8]) ** 2).sum() - 1})
        cs.append({'type': 'ineq', 'fun': lambda z: ((z[8:12] - z[12:16]) ** 2).sum() - 1})
        for (i, j) in [(0, 2), (0, 3), (1, 2), (1, 3)]:
            cs.append({'type': 'ineq', 'fun': (lambda z, i=i, j=j: z[16] - ((z[4 * i:4 * i + 4] - z[4 * j:4 * j + 4]) ** 2).sum() + 1)})
        bt = np.inf; bz = None
        for st in range(NST):
            z0 = np.r_[rng.normal(size=16) * 0.35, 0.5]
            res = minimize(lambda z: z[16], z0, jac=lambda z: np.r_[np.zeros(16), 1.0], constraints=cs, method='SLSQP', options={'maxiter': 500, 'ftol': 1e-12})
            z = res.x
            viol = min(c['fun'](z) for c in cs)
            if viol > -1e-7 and z[16] < bt: bt = z[16]; bz = z.copy()
        best[(ka, kb)] = (bt, bz)
        print('cells (+n lower %d, -n upper %d): min over starts of max cross dist^2 - 1 = %.5f' % (ka, kb, bt), flush=True)
tmin = min(v[0] for v in best.values()); k = min(best, key=lambda q: best[q][0])
print('mode %s r %.4f: min t = %.5f at cells %s; witness a,b,c,d =' % (mode, r, tmin, k), np.round(best[k][1][:16].reshape(4, 4), 3) if best[k][1] is not None else None)

