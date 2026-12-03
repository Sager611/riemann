#!/usr/bin/env python3
"""hybrid38.py (agent ub38): Haar E_1 of sets that defeat BOTH aligned pole fans. Finds a witness tuple (a,b in one lower cell of
fan(+n), c,d in one upper cell of fan(-n), |a-b| = |c-d| = 1, cross distances < 1) with maximal slack, then adds the one-sided
polar partners (sphere + interior) compatible with the witnesses, trims to diameter <= 1, saves .npy (owner column) for grow38.
Usage: hybrid38.py MODE r NSTART SIDE OUT.npy   (SIDE = +1 / -1: side of the polar partners)"""
import sys, itertools, numpy as np
from scipy.optimize import minimize
sys.path.insert(0, __file__.rsplit('/', 1)[0])
from geo38 import reg_tet, short_vertex
from anat38 import haar, cells
mode, r, NST, SIDE, OUT = sys.argv[1], float(sys.argv[2]), int(sys.argv[3]), float(sys.argv[4]), sys.argv[5]
P = reg_tet(r) if mode == 'reg' else short_vertex(r); n = np.array([0, 0, 0, 1.0]); R = np.sqrt(r)
T = np.array([[1, 1, 1], [1, -1, -1], [-1, 1, -1], [-1, -1, 1]], float) / np.sqrt(3)
Ph = P[:, :3] / np.linalg.norm(P[:, :3], axis=1, keepdims=True)
U_, S_, Vt = np.linalg.svd(Ph.T @ T); Ga = U_ @ Vt
if np.linalg.det(Ga) < 0: U_[:, -1] *= -1; Ga = U_ @ Vt
t = (Ga @ T.T).T
def fan(s): return np.vstack([s * n, np.hstack([np.sqrt(15) / 4 * t, -s / 4 * np.ones((4, 1))])])
VA, VB = fan(1.0), fan(-1.0)
rng = np.random.default_rng(13)
def pt(z, i): return z[4 * i:4 * i + 4]
best = (np.inf, None)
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
            if ok and z[16] < best[0]: best = (z[16], z.copy())
W = best[1][:16].reshape(4, 4); print('witness slack t = %.5f' % best[0]); print(np.round(W, 4))
X = np.vstack([P, W]); own = [-1] * len(P) + [-1, len(P), -1, len(P) + 2]
# polar partners compatible with the witnesses
c0 = (2 * r - 1) / (2 * r); Ys = []; ow = []
for a in range(len(P)):
    Uu = rng.normal(size=(3000, 4)); Uu /= np.linalg.norm(Uu, axis=1, keepdims=True); Y = P[a] + Uu
    pa = P[a] / R; Wv = rng.normal(size=(3000, 4)); Wv -= np.outer(Wv @ pa, pa); Wv /= np.linalg.norm(Wv, axis=1, keepdims=True)
    Y = np.vstack([Y, R * (c0 * pa + np.sqrt(1 - c0 * c0) * Wv)])
    ok = ((Y ** 2).sum(1) <= r + 1e-12) & (SIDE * Y[:, 3] >= 0)
    for q in X: ok &= ((Y - q) ** 2).sum(1) <= 1 + 1e-12
    Ys.append(Y[ok]); ow += [a] * int(ok.sum())
Y = np.vstack(Ys); ow = np.array(ow)
nY = (Y ** 2).sum(1)
while True:
    D2 = nY[:, None] + nY[None] - 2 * Y @ Y.T; cnt = (D2 > 1 + 1e-12).sum(1)
    if len(Y) == 0 or cnt.max() == 0: break
    k = np.argmax(cnt); Y = np.delete(Y, k, 0); ow = np.delete(ow, k); nY = np.delete(nY, k)
X = np.vstack([X, Y]); own = np.r_[own, ow]
D = np.sqrt(np.maximum(((X[:, None] - X[None]) ** 2).sum(-1), 0)); print('points %d (partners %d), max dist %.12f' % (len(X), len(Y), D.max()))
np.save(OUT, np.hstack([X, np.array(own, float)[:, None]]))
# Haar E_1 with all hub-partner pairs (owner) + witness pairs
I = np.array([o for o in own if o >= 0]); J = np.array([i for i, o in enumerate(own) if o >= 0]); E = 0.0
rg = np.random.default_rng(12345)
for s in range(0, 10000, 1000):
    Qs = haar(1000, rg); CL = cells(X, Qs); same = CL[:, I] == CL[:, J]
    for k in range(5): E += (same & (CL[:, J] == k)).any(1).sum()
print('mode %s r %.4f side %+d: Haar E_1 = %.4f (10,000 rotations)' % (mode, r, SIDE, E / 10000))

