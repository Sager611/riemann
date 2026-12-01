#!/usr/bin/env python3
"""simplex8: Reuleaux-inscribability.  Given X ⊂ R^n (diam 1), search a regular unit n-simplex Δ = {c + Q e_i} with
X ⊂ ⋂_{d ∈ Δ} B(d, 1) (then X splits into n+1 parts by Corollary C, n <= 8).  Minimise t s.t. |x - d|^2 <= 1 + t.
Test family: X = V ∪ {(c_H, -s1), (c_H, +s2)} with V a regular (n-1)-simplex (K_n) in the hyperplane x_n = 0, centred at 0.
Usage: inscribe.py n s1 s2 starts seed"""
import sys, json, math, numpy as np
from scipy.optimize import minimize
from scipy.linalg import expm
n, s1, s2, NS, seed = int(sys.argv[1]), float(sys.argv[2]), float(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5])
rng = np.random.default_rng(seed)
def simplex(m):   # m+1 points in R^m, regular, unit edge, centred
    E = np.eye(m + 1) - 1.0 / (m + 1); U, s, Vt = np.linalg.svd(E); P = U[:, :m] * s[:m]
    return P / np.linalg.norm(P[0] - P[1])
Vn = simplex(n - 1); V = np.c_[Vn, np.zeros(n)]
X = np.r_[V, [np.r_[np.zeros(n - 1), -s1]], [np.r_[np.zeros(n - 1), s2]]]
D = np.sqrt(((X[:, None] - X[None]) ** 2).sum(-1)); assert D.max() <= 1 + 1e-9, D.max()
S0 = simplex(n)
iu = np.triu_indices(n, 1); npar = n + len(iu[0])
def verts(p):
    A = np.zeros((n, n)); A[iu] = p[n:]; A = A - A.T
    return p[:n] + S0 @ expm(A).T
def viol(p):
    Dv = verts(p); return ((X[:, None] - Dv[None]) ** 2).sum(-1).ravel() - 1
best = (1e9, None)
for st in range(NS):
    p0 = np.r_[rng.normal(size=n) * 0.1, rng.normal(size=len(iu[0])) * rng.uniform(0.1, 2)]
    z0 = np.r_[p0, max(0, viol(p0).max())]
    r = minimize(lambda z: z[-1], z0, constraints=[{'type': 'ineq', 'fun': lambda z: z[-1] - viol(z[:-1])}], method='SLSQP', options={'maxiter': 2000, 'ftol': 1e-14})
    v = viol(r.x[:-1]).max()
    if v < best[0]: best = (v, r.x[:-1])
print(json.dumps({'n': n, 's1': s1, 's2': s2, 'min over simplices of max(|x-d|^2 - 1)': round(best[0], 6), 'inscribable': bool(best[0] <= 1e-7)}))
