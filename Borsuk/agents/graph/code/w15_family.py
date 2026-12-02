#!/usr/bin/env python3
"""W15 = Γ19[{0..14}] in R^5 via the reflection family (d04, d15, theta): x_0..x_5 = simplex with D04, D15 free (other pairs 1),
x_6 on the circle CN{1,3,4,5}, x_i = reflection of x_{i-4} in aff R_i, R_i = {i-7,i-5,i-3,i-2,i-1} (7 <= i <= 14).
Residual: the 4 extra W15 edges (0,12), (1,13), (0,14), (2,14) must be unit; non-edges <= 1; reports min pairwise distance.
Local minimisation of the residual from a grid of starts; prints the best minima with their min distance and closest pair.
Usage: w15_family.py GRID STARTS SEED"""
import sys, json, numpy as np
from scipy.optimize import minimize
GRID, ST, seed = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3])
rng = np.random.default_rng(seed)
N = 19; S = {1, 2, 3, 5, 7}; S |= {N - s for s in S}
adj = lambda i, j: ((j - i) % N) in S
W = 15
def circum(Ps):
    p0 = Ps[0]; A = Ps[1:] - p0; G = A @ A.T; b = 0.5 * np.einsum('ij,ij->i', A, A)
    lam = np.linalg.solve(G, b); c = p0 + lam @ A
    return c, float(np.sum((Ps[0] - c) ** 2)), A
def build(p):
    d04, d15, th = p
    D = np.ones((6, 6)) - np.eye(6); D[0, 4] = D[4, 0] = d04; D[1, 5] = D[5, 1] = d15
    P6 = np.eye(6) - 1 / 6; G = -0.5 * P6 @ D @ P6
    w, V = np.linalg.eigh(G)
    if w.min() < -1e-12: return None
    X = np.zeros((W, 5)); X[:6] = (V * np.sqrt(np.clip(w, 0, None)))[:, 1:]
    c, R2, A = circum(X[[1, 3, 4, 5]])
    if R2 >= 1: return None
    U, s_, Vt = np.linalg.svd(A); comp = Vt[3:]
    X[6] = c + np.sqrt(1 - R2) * (np.cos(th) * comp[0] + np.sin(th) * comp[1])
    for i in range(7, W):
        R = X[[i - 7, i - 5, i - 3, i - 2, i - 1]]; B = R[1:] - R[0]
        U, s_, Vt = np.linalg.svd(B); nrm = Vt[4]
        y = X[i - 4]; X[i] = y - 2 * np.dot(y - R[0], nrm) * nrm
    return X
def resid(p, report=False):
    if not (0 < p[0] <= 1 and 0 < p[1] <= 1): return 1e3
    X = build(p)
    if X is None: return 1e3
    val = 0.0
    for i in range(W):
        for j in range(i + 1, W):
            d = float(np.sum((X[i] - X[j]) ** 2))
            if adj(i, j): val += (d - 1) ** 2
            else: val += max(d - 1, 0) ** 2
    if report:
        md = min((float(np.sum((X[i] - X[j]) ** 2)), i, j) for i in range(W) for j in range(i + 1, W))
        return val, md
    return val
res = []
for t in range(ST):
    p0 = [rng.uniform(0.05, 1), rng.uniform(0.05, 1), rng.uniform(0, 2 * np.pi)]
    r = minimize(resid, p0, method='Nelder-Mead', options={'xatol': 1e-10, 'fatol': 1e-14, 'maxiter': 1500})
    val, md = resid(r.x, True)
    res.append((val, [round(float(v), 6) for v in r.x], md))
    print(json.dumps({'t': t, 'resid': val, 'p': [round(float(v), 5) for v in r.x], 'minsq': [round(md[0], 6), md[1], md[2]]}), flush=True)
res.sort(key=lambda t: t[0])
for v, p, md in res[:12]:
    print(json.dumps({'resid': v, 'params(d04,d15,th)': p, 'min_sqdist_pair': [round(md[0], 6), md[1], md[2]]}))
