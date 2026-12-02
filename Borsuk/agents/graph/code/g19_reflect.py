#!/usr/bin/env python3
"""Γ19 = Cay(Z19, ±{1,2,3,5,7}) in R^5: reflection recursion.  For i >= 7, x_i is at distance 1 from R_i = {i-7,i-5,i-3,i-2,i-1}
and so is x_{i-4}; if R_i is affinely independent (spans a hyperplane H_i), x_i = reflection of x_{i-4} in H_i.
Free parameters: D04 = |x0-x4|^2, D15 = |x1-x5|^2 (K = {0..5} has all other pairs at distance 1) and the angle of x6 on the
circle of points at distance 1 from {1,3,4,5}.  Scans the parameter cube and reports the residual of all remaining constraints.
Usage: g19_reflect.py GRID OUT"""
import sys, json, numpy as np
GRID, OUT = int(sys.argv[1]), sys.argv[2]
N = 19; S = {1, 2, 3, 5, 7}; S |= {N - s for s in S}
adj = lambda i, j: ((j - i) % N) in S
def mds(D):
    n = D.shape[0]; P = np.eye(n) - 1.0 / n; G = -0.5 * P @ D @ P
    w, V = np.linalg.eigh(G); w = np.clip(w, 0, None)
    X = V * np.sqrt(w); return X[:, -5:] if X.shape[1] >= 5 else X
def circum(Ps):
    """circumcentre (in affine hull) and radius^2 of affinely independent points Ps (k x 5)"""
    p0 = Ps[0]; A = Ps[1:] - p0                      # (k-1) x 5
    G = A @ A.T; b = 0.5 * np.einsum('ij,ij->i', A, A)
    lam = np.linalg.solve(G, b); c = p0 + lam @ A
    return c, float(np.sum((Ps[0] - c) ** 2)), A
def build(d04, d15, th):
    D = np.ones((6, 6)) - np.eye(6); D[0, 4] = D[4, 0] = d04; D[1, 5] = D[5, 1] = d15
    G = -0.5 * (np.eye(6) - 1 / 6) @ D @ (np.eye(6) - 1 / 6)
    w, V = np.linalg.eigh(G)
    if w.min() < -1e-12: return None, 'K not EDM'
    X = np.zeros((19, 5)); X[:6] = (V * np.sqrt(np.clip(w, 0, None)))[:, 1:]     # 6 points in R^5 (drop the zero eigenvalue)
    Q = X[[1, 3, 4, 5]]; c, R2, A = circum(Q)
    if R2 >= 1: return None, 'no point 6'
    # orthonormal basis of complement of span(A) (A: 3 x 5)
    U, s_, Vt = np.linalg.svd(A); comp = Vt[3:]          # 2 x 5
    rho = np.sqrt(1 - R2); X[6] = c + rho * (np.cos(th) * comp[0] + np.sin(th) * comp[1])
    vol = []
    for i in range(7, 19):
        R = X[[i - 7, i - 5, i - 3, i - 2, i - 1]]; B = R[1:] - R[0]       # 4 x 5
        U, s_, Vt = np.linalg.svd(B); nrm = Vt[4]; vol.append(float(np.prod(s_)))
        y = X[i - 4]; X[i] = y - 2 * np.dot(y - R[0], nrm) * nrm
    return X, min(vol)
def residual(X):
    worst = 0.0; viol = None; tot = 0.0
    for i in range(19):
        for j in range(i + 1, 19):
            d = float(np.sum((X[i] - X[j]) ** 2))
            if adj(i, j): r = abs(d - 1)
            else: r = max(d - 1, 0) + (1e-3 - d if d < 1e-3 else 0)
            tot += r * r
            if r > worst: worst, viol = r, (i, j, round(d, 4))
    return worst, viol, tot
res = []
best = (np.inf, None)
grid = np.linspace(0.02, 1.0, GRID)
for d04 in grid:
    for d15 in grid:
        for th in np.linspace(0, 2 * np.pi, 2 * GRID, endpoint=False):
            X, info = build(d04, d15, th)
            if X is None: continue
            w, v, tot = residual(X)
            if tot < best[0]: best = (tot, (float(d04), float(d15), float(th), w, v, info))
print(json.dumps({'grid': GRID, 'best_sumsq': best[0], 'at': best[1]}))
