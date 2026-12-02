#!/usr/bin/env python3
"""simplex8: heuristic worst case of Reuleaux-inscribability for K_n-sets.  X = V ∪ P (V regular (n-1)-simplex, unit edge,
in x_n = 0; P = m extra points in W = ⋂ B(v_j,1), diam X <= 1).  g(X) = min over unit regular n-simplices Δ of
max_{x,d} (|x-d|^2 - 1).  Outer: random search + local perturbation maximising g; inner: multistart SLSQP.
Usage: inscribe_search.py n m outer inner seed"""
import sys, json, math, numpy as np
from scipy.optimize import minimize
from scipy.linalg import expm
n, m, OUT, INN, seed = (int(a) for a in sys.argv[1:6]); rng = np.random.default_rng(seed)
def simplex(k):
    E = np.eye(k + 1) - 1.0 / (k + 1); U, s, Vt = np.linalg.svd(E); P = U[:, :k] * s[:k]; return P / np.linalg.norm(P[0] - P[1])
V = np.c_[simplex(n - 1), np.zeros(n)]; S0 = simplex(n); iu = np.triu_indices(n, 1)
h = math.sqrt(1 - (V[0] ** 2).sum())
def verts(p):
    A = np.zeros((n, n)); A[iu] = p[n:]; A = A - A.T; return p[:n] + S0 @ expm(A).T
def g(X, starts):
    best = 1e9
    for st in range(starts):
        if st == 0: p0 = np.zeros(n + len(iu[0]))
        else: p0 = np.r_[rng.normal(size=n) * 0.1, rng.normal(size=len(iu[0])) * rng.uniform(0.1, 2)]
        viol = lambda p: ((X[:, None] - verts(p)[None]) ** 2).sum(-1).ravel() - 1
        z0 = np.r_[p0, max(0, viol(p0).max())]
        r = minimize(lambda z: z[-1], z0, constraints=[{'type': 'ineq', 'fun': lambda z: z[-1] - viol(z[:-1])}], method='SLSQP', options={'maxiter': 800, 'ftol': 1e-12})
        best = min(best, viol(r.x[:-1]).max())
    return best
def valid(P):
    X = np.r_[V, P]
    if ((P[:, None] - V[None]) ** 2).sum(-1).max() > 1: return False
    return np.sqrt(((X[:, None] - X[None]) ** 2).sum(-1)).max() <= 1 + 1e-12
def rand_pt():
    while True:
        x = rng.normal(size=n) * 0.4; x[-1] = rng.uniform(-h, h)
        if ((x - V) ** 2).sum(1).max() <= 1: return x
best = (-1, None)
INIT = sys.argv[6] if len(sys.argv) > 6 else ''
if INIT == 'axis':   # start from the axis pair ±1/2 plus (m-2) random points near the axis at mid heights
    P = [np.r_[np.zeros(n - 1), 0.5], np.r_[np.zeros(n - 1), -0.5]]
    while len(P) < m:
        x = np.r_[rng.normal(size=n - 1) * 0.1, rng.uniform(-0.4, 0.4)]
        P.append(x)
    P = np.array(P)
    if valid(P): best = (g(np.r_[V, P], INN), P); print(json.dumps({'init_axis_g': round(best[0], 5)}), flush=True)
for it in range(OUT):
    if best[1] is None or rng.random() < 0.3:
        P = np.array([rand_pt() for _ in range(m)])
    else:
        P = best[1] + rng.normal(size=best[1].shape) * 0.05
    if not valid(P): continue
    val = g(np.r_[V, P], INN)
    if val > best[0]: best = (val, P); print(json.dumps({'it': it, 'g': round(val, 5), 'heights': np.round(P[:, -1], 3).tolist()}), flush=True)
print(json.dumps({'n': n, 'm': m, 'worst g found': round(best[0], 5), 'P': np.round(best[1], 4).tolist()}))
