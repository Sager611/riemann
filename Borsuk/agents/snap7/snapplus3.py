#!/usr/bin/env python3
"""snap7 snapplus3: best homothety for the reduction (regular top of row m) -> (face G of k contacts), m <= 7 in R^7. NUMERICAL.
Homothety sigma(x) = c + lam (x - o) (any homothety with ratio lam; c = sigma(o)); by symmetry and convexity c = o_G + gamma e,
e = (o - o_G)/|o - o_G|. For fixed lam the feasible gammas form an interval (conditions convex in c); feasibility is monotone in lam
(compose with the homothety about o_G of ratio mu < 1). Conditions, with Omega = B(o, R) cap_i B(p_i, 1):
 (i)  max_{x in Omega} |gamma e + lam (x - o)| <= R_G,   (ii) max_{x in Omega} |(p - o_G) - gamma e - lam (x - o)| <= 1  (p in G).
max_{x in Omega}|x - q|^2 = max_{y in Omega cap span Delta} min(R^2 + |q|^2 - 2<y,q>, 1 + |q|^2 - R^2 + 2<y, p_i - q>): concave programme.
Then J = (sigma(K) cup G)/diam is a row-k set, r_J in [R_G^2, R_G^2/lam^2], and t(K) <= t(J)/lam. Usage: snapplus3.py m k [r]"""
import sys, json, numpy as np
from scipy.optimize import minimize
m, k = int(sys.argv[1]), int(sys.argv[2])
r = float(eval(sys.argv[3])) if len(sys.argv) > 3 else (m - 1) / (2 * m); R = np.sqrt(r)     # regular simplex inscribed at radius^2 r <= top(m)
assert r <= (m - 1) / (2 * m) + 1e-15
E = np.eye(m) - 1.0 / m; U, s, Vt = np.linalg.svd(E); P = U[:, :m - 1] * s[:m - 1]; P *= R / np.linalg.norm(P, axis=1)[:, None]
G = P[:k]; oG = G.mean(0); dG = np.linalg.norm(oG); e = -oG / dG; RG = np.sqrt(r - dG * dG)
def maxprog(q):
    def negf(z): return -z[-1]
    cons = [{'type': 'ineq', 'fun': lambda z: R * R + q @ q - 2 * z[:-1] @ q - z[-1]},
            {'type': 'ineq', 'fun': lambda z: 1 + q @ q - R * R + 2 * (P - q) @ z[:-1] - z[-1]},
            {'type': 'ineq', 'fun': lambda z: R * R - z[:-1] @ z[:-1]},
            {'type': 'ineq', 'fun': lambda z: 1 - ((P - z[:-1]) ** 2).sum(1)}]
    best = (-np.inf, None); nq = max(np.linalg.norm(q), 1e-9)
    for y0 in [np.zeros(m - 1), -0.6 * R * q / nq, 0.6 * R * q / nq]:
        res = minimize(negf, np.r_[y0, 0.0], constraints=cons, method='SLSQP', options={'maxiter': 1000, 'ftol': 1e-15})
        y = res.x[:-1]
        if R * R - y @ y >= -1e-11 and (1 - ((P - y) ** 2).sum(1)).min() >= -1e-11:
            val = min(R * R + q @ q - 2 * y @ q, (1 + q @ q - R * R + 2 * (P - q) @ y).min())
            if val > best[0]: best = (val, y)
    return best
def viols(lam, g):
    v1 = lam * lam * maxprog(-g * e / lam)[0] - RG * RG                     # o = 0
    v2 = lam * lam * maxprog(((G[0] - oG) - g * e) / lam)[0] - 1
    return v1, v2
def best_gamma(lam):
    f = lambda g: max(viols(lam, g))
    a, b = -1.5, 0.5; gr = (5 ** .5 - 1) / 2
    c, d = b - gr * (b - a), a + gr * (b - a); fc, fd = f(c), f(d)
    for _ in range(50):
        if fc < fd: b, d, fd = d, c, fc; c = b - gr * (b - a); fc = f(c)
        else: a, c, fc = c, d, fd; d = a + gr * (b - a); fd = f(d)
    g = (a + b) / 2; return g, f(g)
lo, hi = 0.5, 1.0
assert best_gamma(lo)[1] <= 0
for _ in range(32):
    mid = (lo + hi) / 2
    if best_gamma(mid)[1] <= 0: lo = mid
    else: hi = mid
lam = lo; g, fv = best_gamma(lam); v1, v2 = viols(lam, g)
_, y1 = maxprog(-g * e / lam); _, y2 = maxprog(((G[0] - oG) - g * e) / lam)
d = dG; t = d + np.sqrt(1 - RG * RG); eps = (d + R - RG) / (R + t)
print(json.dumps({'m': m, 'k': k, 'r': r, 'RG2': round(RG * RG, 6), 'X_snap': round(1 - eps, 6), 'gamma_snap': round(float(-eps * t + d), 6), 'lam_plus': round(lam, 6),
                  'gamma_plus': round(float(g), 6), 'viol_i': float(v1), 'viol_ii': float(v2), 'bound_sqrt': round(float(np.sqrt(RG * RG / r)), 6),
                  'y1': [float(x) for x in y1], 'y2': [float(x) for x in y2]}))
