#!/usr/bin/env python3
"""dich38b.py (agent ub38): can one diameter-1 Open4 set defeat the pole fans (+n, -n; aligned) AND T4 (cap x4 <= C, frame
max x4 <= 1/2) at once?  Case B: a point g with x4 <= -1/2 (so T4- is inapplicable and max x4 <= 1/2 is forced by width), pairs
(a,b) in one lower cell of fan(+n), (c,d) in one upper cell of fan(-n), (e,f) in one T4 part, each pair at distance >= 1; all points
in Omega; minimise t = max over the other pairs of |.|^2 - 1.  min t > 0 => this case is impossible (numerical).
Usage: dich38b.py MODE r NSTART [C]"""
import sys, itertools, numpy as np
from scipy.optimize import minimize
sys.path.insert(0, __file__.rsplit('/', 1)[0])
from geo38 import reg_tet, short_vertex
mode, r, NST = sys.argv[1], float(sys.argv[2]), int(sys.argv[3]); C = float(sys.argv[4]) if len(sys.argv) > 4 else -7 / 32
ONLY = tuple(int(v) for v in sys.argv[5].split(',')) if len(sys.argv) > 5 else None
SAVE = sys.argv[6] if len(sys.argv) > 6 else None
P = reg_tet(r) if mode == 'reg' else short_vertex(r); n = np.array([0, 0, 0, 1.0])
T = np.array([[1, 1, 1], [1, -1, -1], [-1, 1, -1], [-1, -1, 1]], float) / np.sqrt(3)
Ph = P[:, :3] / np.linalg.norm(P[:, :3], axis=1, keepdims=True)
U, S, Vt = np.linalg.svd(Ph.T @ T); Ga = U @ Vt
if np.linalg.det(Ga) < 0: U[:, -1] *= -1; Ga = U @ Vt
t = (Ga @ T.T).T
def fan(s): return np.vstack([s * n, np.hstack([np.sqrt(15) / 4 * t, -s / 4 * np.ones((4, 1))])])
VA, VB = fan(1.0), fan(-1.0)
NP = 7  # a b c d e f g
rng = np.random.default_rng(7)
def pt(z, i): return z[4 * i:4 * i + 4]
def base_cons():
    cs = []
    for i in range(NP):
        cs.append({'type': 'ineq', 'fun': (lambda z, i=i: r - (pt(z, i) ** 2).sum())})
        for p in P: cs.append({'type': 'ineq', 'fun': (lambda z, i=i, p=p: 1 - ((pt(z, i) - p) ** 2).sum())})
    return cs
def cell(i, V, k): return [{'type': 'ineq', 'fun': (lambda z, i=i, j=j: pt(z, i) @ (V[k] - V[j]))} for j in range(5) if j != k]
def t4part(i, part):
    if part == 0: return [{'type': 'ineq', 'fun': (lambda z, i=i: C - pt(z, i)[3])}]
    a = part - 1
    cs = [{'type': 'ineq', 'fun': (lambda z, i=i: pt(z, i)[3] - C)}]
    for b in range(4):
        if b != a: cs.append({'type': 'ineq', 'fun': (lambda z, i=i, b=b: pt(z, i) @ (P[a] - P[b]))})
    return cs
pairs = [(0, 1), (2, 3), (4, 5)]
best = (np.inf, None, None)
for ka in range(1, 5):
    for kb in range(1, 5):
        for part in range(5):
            if ONLY is not None and (ka, kb, part) != ONLY: continue
            cs = base_cons() + cell(0, VA, ka) + cell(1, VA, ka) + cell(2, VB, kb) + cell(3, VB, kb) + t4part(4, part) + t4part(5, part)
            cs.append({'type': 'ineq', 'fun': lambda z: -0.5 - pt(z, 6)[3]})
            for (i, j) in pairs: cs.append({'type': 'eq', 'fun': (lambda z, i=i, j=j: ((pt(z, i) - pt(z, j)) ** 2).sum() - 1)})
            for i, j in itertools.combinations(range(NP), 2):
                if (i, j) in pairs: continue
                cs.append({'type': 'ineq', 'fun': (lambda z, i=i, j=j: z[4 * NP] - ((pt(z, i) - pt(z, j)) ** 2).sum() + 1)})
            for st in range(NST):
                z0 = np.r_[rng.normal(size=4 * NP) * 0.35, 0.5]
                res = minimize(lambda z: z[4 * NP], z0, jac=lambda z: np.r_[np.zeros(4 * NP), 1.0], constraints=cs, method='SLSQP', options={'maxiter': 600, 'ftol': 1e-12})
                z = res.x; viol = min((c['fun'](z) if c['type'] == 'ineq' else -abs(c['fun'](z))) for c in cs)
                if viol > -1e-9 and z[4 * NP] < best[0]: best = (z[4 * NP], (ka, kb, part), z.copy())
    print('pole+ cell %d done; best t so far %.5f' % (ka, best[0]), flush=True)
print('mode %s r %.4f C %.5f case B: min t = %.5f at (pole+ cell, pole- cell, T4 part) = %s' % (mode, r, C, best[0], best[1]))
if best[2] is not None:
    W = best[2][:4 * NP].reshape(NP, 4); print(np.round(W, 3))
    if SAVE:
        X = np.vstack([P, W]); m = len(P); own = [-1] * m + [-1, m, -1, m + 2, -1, m + 4, -1]
        np.save(SAVE, np.hstack([X, np.array(own, float)[:, None]]))

