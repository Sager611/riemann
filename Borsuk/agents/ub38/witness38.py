#!/usr/bin/env python3
"""witness38.py (agent ub38): many witness tuples (a,b in one lower cell of the +n pole fan, c,d in one upper cell of the -n pole fan,
|a-b| = |c-d| = 1, cross distances < 1) for a configuration; writes seeds (contacts + tuple, owner column) for grow38L.
Usage: witness38.py MODE r NSTART OUTPREFIX"""
import sys, numpy as np
from scipy.optimize import minimize
sys.path.insert(0, __file__.rsplit('/', 1)[0])
from geo38 import reg_tet, short_vertex
mode, r, NST, pre = sys.argv[1], float(sys.argv[2]), int(sys.argv[3]), sys.argv[4]
P = reg_tet(r) if mode == 'reg' else short_vertex(r); n = np.array([0, 0, 0, 1.0])
T = np.array([[1, 1, 1], [1, -1, -1], [-1, 1, -1], [-1, -1, 1]], float) / np.sqrt(3)
Ph = P[:, :3] / np.linalg.norm(P[:, :3], axis=1, keepdims=True)
U_, S_, Vt = np.linalg.svd(Ph.T @ T); Ga = U_ @ Vt
if np.linalg.det(Ga) < 0: U_[:, -1] *= -1; Ga = U_ @ Vt
t = (Ga @ T.T).T
def fan(s): return np.vstack([s * n, np.hstack([np.sqrt(15) / 4 * t, -s / 4 * np.ones((4, 1))])])
VA, VB = fan(1.0), fan(-1.0)
rng = np.random.default_rng(29)
def pt(z, i): return z[4 * i:4 * i + 4]
sols = []
for ka in range(1, 5):
    for kb in range(1, 5):
        cs = []
        for i in range(4):
            cs.append({'type': 'ineq', 'fun': (lambda z, i=i: r - 1e-9 - (pt(z, i) ** 2).sum())})
            for p in P: cs.append({'type': 'ineq', 'fun': (lambda z, i=i, p=p: 1 - 1e-9 - ((pt(z, i) - p) ** 2).sum())})
        for (i, V, k) in [(0, VA, ka), (1, VA, ka), (2, VB, kb), (3, VB, kb)]:
            for j in range(5):
                if j != k: cs.append({'type': 'ineq', 'fun': (lambda z, i=i, V=V, k=k, j=j: pt(z, i) @ (V[k] - V[j]) - 1e-6)})
        cs.append({'type': 'eq', 'fun': lambda z: ((pt(z, 0) - pt(z, 1)) ** 2).sum() - 1})
        cs.append({'type': 'eq', 'fun': lambda z: ((pt(z, 2) - pt(z, 3)) ** 2).sum() - 1})
        for (i, j) in [(0, 2), (0, 3), (1, 2), (1, 3)]:
            cs.append({'type': 'ineq', 'fun': (lambda z, i=i, j=j: z[16] - ((pt(z, i) - pt(z, j)) ** 2).sum() + 1)})
        for st in range(NST):
            z0 = np.r_[rng.normal(size=16) * 0.35, 0.5]
            res = minimize(lambda z: z[16], z0, jac=lambda z: np.r_[np.zeros(16), 1.0], constraints=cs, method='SLSQP', options={'maxiter': 600, 'ftol': 1e-13})
            z = res.x; ok = all((c['fun'](z) > -1e-9) if c['type'] == 'ineq' else abs(c['fun'](z)) < 1e-9 for c in cs)
            if ok and z[16] < -0.005: sols.append((z[16], ka, kb, z[:16].reshape(4, 4)))
# diverse: keep solutions whose tuples differ by > 0.1 from those kept
sols.sort(key=lambda s: s[0]); kept = []
for s in sols:
    if all(np.abs(s[3] - k[3]).max() > 0.1 for k in kept): kept.append(s)
for i, (tt, ka, kb, W) in enumerate(kept):
    X = np.vstack([P, W]); own = [-1] * len(P) + [-1, len(P), -1, len(P) + 2]
    np.save('%s_%d.npy' % (pre, i), np.hstack([X, np.array(own, float)[:, None]]))
    print('tuple %d: slack %.4f cells (%d,%d) heights %s' % (i, tt, ka, kb, np.round(W[:, 3], 3)))

