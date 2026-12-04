#!/usr/bin/env python3
"""jung8 (numerical exploration, NOT a certificate): unit-sphere closure of the P2L pool.
Embed points in R^9 coordinates: x = (mu/sqrt2 in R^8 restricted to sum-hyperplane, s) -> use mu/sqrt2 and s directly
(|x-y|^2 = |mu-mu'|^2/2 + (s-s')^2).  New points: intersections of 8 unit spheres centred at pool points (7 linear eqs
in the 8-dim affine space + 1 quadratic), kept if inside W (tol) and within distance <= 1 + tol of >= MINC pool points
incl. all of V.  Then: unit graph (|d-1| < 1e-9) of the whole closure; 9-colourable with V precoloured?  
Usage: closure.py pool.json n_trials seed"""
import json, sys, numpy as np
from fractions import Fraction as F
from pysat.solvers import Solver
D = json.load(open(sys.argv[1])); T, seed = int(sys.argv[2]), int(sys.argv[3]); rng = np.random.default_rng(seed)
def fl(e): return float(F(e[0])) + float(F(e[1])) * 6 ** 0.5
P = np.array([[fl(u) for u in p[0]] + [fl(p[1])] for p in D['points']])     # (n, 9): mu (8) + s
# orthonormal coords: Y = (mu/sqrt2, s) lives in R^9 but mu sums to 1 -> affine 8-dim; distances Euclidean in Y
def Y(Pm): return np.c_[Pm[:, :8] / np.sqrt(2), Pm[:, 8]]
YP = Y(P); n0 = len(YP)
# basis of the affine 8-space: directions with sum of first 8 coords = 0
Bm = np.zeros((8, 9)); 
for i in range(7): Bm[i, i] = 1 / np.sqrt(2); Bm[i, 7] = -1 / np.sqrt(2)
Bm[7, 8] = 1.0
Q, _ = np.linalg.qr(Bm.T); Q = Q[:, :8]                   # 9x8 orthonormal basis of direction space
o = YP[0]                                                  # origin on the affine space (v_0)
def to8(y): return (y - o) @ Q
X8 = to8(YP)
def W_ok(y8, tol=1e-9):
    y = o + Q @ y8; mu = y[:8] * np.sqrt(2); s = y[8]
    return 1 + 2 * mu.min() - mu @ mu - 2 * s * s >= -tol
new = []
for t in range(T):
    idx = rng.choice(n0, 8, replace=False)
    C = X8[idx]
    A = 2 * (C[1:] - C[0]); b = (C[1:] ** 2).sum(1) - (C[0] ** 2).sum()
    # solve A x = b (7 eqs, 8 unknowns): x = x0 + u * d
    try:
        x0, *_ = np.linalg.lstsq(A, b, rcond=None)
        _, sv, vt = np.linalg.svd(A); d = vt[-1]
        if sv[-1] < 1e-9: continue
    except Exception: continue
    # |x0 + u d - C0|^2 = 1
    w = x0 - C[0]; qa, qb, qc = d @ d, 2 * w @ d, w @ w - 1
    disc = qb * qb - 4 * qa * qc
    if disc < 0: continue
    for u in ((-qb + np.sqrt(disc)) / (2 * qa), (-qb - np.sqrt(disc)) / (2 * qa)):
        x = x0 + u * d
        if not W_ok(x): continue
        dist = np.sqrt(((X8 - x) ** 2).sum(1))
        if (dist[:8] > 1 + 1e-9).any(): continue
        new.append(x)
new = np.array(new) if new else np.zeros((0, 8))
# dedupe
if len(new):
    keep = [0]
    for i in range(1, len(new)):
        if np.min(np.sqrt(((new[keep] - new[i]) ** 2).sum(1))) > 1e-7: keep.append(i)
    new = new[keep]
A_all = np.r_[X8, new]; n = len(A_all)
Dm = np.sqrt(((A_all[:, None] - A_all[None]) ** 2).sum(-1))
U = np.argwhere(np.triu(np.abs(Dm - 1) < 1e-9, 1))
K = 9; S = Solver(name='cd19'); var = lambda v, c: v * K + c + 1
for v in range(n):
    S.add_clause([var(v, c) for c in range(K)])
    for c in range(K):
        for e in range(c + 1, K): S.add_clause([-var(v, c), -var(v, e)])
for v in range(8): S.add_clause([var(v, v)])
for i, j in U:
    for c in range(K): S.add_clause([-var(int(i), c), -var(int(j), c)])
ok = S.solve()
deg = np.bincount(U.ravel(), minlength=n)
print(json.dumps({'pool': n0, 'new_points': int(len(new)), 'total': n, 'unit_edges': int(len(U)),
                  'new_deg_mean': float(deg[n0:].mean()) if len(new) else None, 'colourable_whole': bool(ok)}))
