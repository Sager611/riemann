#!/usr/bin/env python3
"""snap7 snapplus2: best homothety (any centre) for the reduction top(m) -> face of k contacts, regular top of row m in R^7 (m <= 7).
By symmetry + convexity of the feasible centre set, the centre can be taken on the line z = o_G + xi (o - o_G); feasibility is monotone
in the ratio lam (compose with a homothety about o_G). For fixed (lam, xi) the constraints are 'Omega in a ball':
 (i) |lam (x - o_G) + (1-lam) xi (o - o_G)| <= R_G,  (ii) |lam (x - o_G) - (p - o_G) + (1-lam) xi (o - o_G)| <= 1  (p in G),
and max over Omega of |x - q|^2 is a concave programme in y in span(Delta) (free orthogonal direction w, |w|^2 = W(y)).
Prints lam+ (numerical optimum) and the active points y (to build exact infeasibility certificates). Numerical.
Usage: snapplus2.py m k"""
import sys, json, numpy as np
from scipy.optimize import minimize, minimize_scalar
m, k = int(sys.argv[1]), int(sys.argv[2])
r = (m - 1) / (2 * m); R = np.sqrt(r)
E = np.eye(m) - 1.0 / m; U, s, Vt = np.linalg.svd(E); P = U[:, :m - 1] * s[:m - 1]; P *= R / np.linalg.norm(P, axis=1)[:, None]
G = P[:k]; oG = G.mean(0); RG = np.sqrt(r - oG @ oG); v = -oG                     # v = o - o_G (o = 0)
def maxprog(q):
    def negf(z): return -z[-1]
    cons = [{'type': 'ineq', 'fun': lambda z: R * R + q @ q - 2 * z[:-1] @ q - z[-1]},
            {'type': 'ineq', 'fun': lambda z: 1 + q @ q - R * R + 2 * (P - q) @ z[:-1] - z[-1]},
            {'type': 'ineq', 'fun': lambda z: R * R - z[:-1] @ z[:-1]},
            {'type': 'ineq', 'fun': lambda z: 1 - ((P - z[:-1]) ** 2).sum(1)}]
    best = (-np.inf, None)
    for y0 in [np.zeros(m - 1), -0.5 * R * q / max(np.linalg.norm(q), 1e-9), 0.5 * R * q / max(np.linalg.norm(q), 1e-9), P.mean(0) * 0]:
        res = minimize(negf, np.r_[y0, 0.0], constraints=cons, method='SLSQP', options={'maxiter': 1000, 'ftol': 1e-15})
        y = res.x[:-1]
        if R * R - y @ y >= -1e-11 and (1 - ((P - y) ** 2).sum(1)).min() >= -1e-11:
            val = min(R * R + q @ q - 2 * y @ q, (1 + q @ q - R * R + 2 * (P - q) @ y).min())
            if val > best[0]: best = (val, y)
    return best
def slack(lam, xi):
    """min over constraints of (rho^2 - max|x - q|^2) scaled: >= 0 feasible"""
    # sigma(x) = (1-lam) z + lam x, z = oG + xi v. (i) |sigma(x) - oG| <= RG  <=>  |x - q1| <= RG/lam, q1 = oG - (1-lam) xi v / lam
    q1 = oG - (1 - lam) * xi * v / lam
    s1 = (RG / lam) ** 2 - maxprog(q1)[0]
    q2 = oG + ((G[0] - oG) - (1 - lam) * xi * v) / lam
    s2 = (1 / lam) ** 2 - maxprog(q2)[0]
    return min(s1, s2), s1, s2
def lam_max(xi):
    a, b = 0.5, 1.0
    if slack(a, xi)[0] < 0: return 0.0
    for _ in range(45):
        c = (a + b) / 2
        if slack(c, xi)[0] >= 0: a = c
        else: b = c
    return a

if len(sys.argv) > 3 and sys.argv[3] == 'scan':
    def lam_sep(xi, which):
        a, b = 0.5, 1.0
        if slack(a, xi)[which] < 0: return 0.0
        for _ in range(30):
            c = (a + b) / 2
            if slack(c, xi)[which] >= 0: a = c
            else: b = c
        return a
    for xi in [-30, -20, -16, -12, -9, -7, -6, -5, -4.5, -4, -3.5, -3, -2.5, -2, -1.5, -1, -0.5, 0]:
        print('xi = %7.2f  lam_(i) = %.5f  lam_(ii) = %.5f' % (xi, lam_sep(xi, 1), lam_sep(xi, 2)))
    sys.exit(0)
# SNAP's centre: |p - z| = 1: z = oG - sqrt(1 - RG^2) e, e = v/|v|  => xi = -sqrt(1 - RG^2)/|v|
xs = -np.sqrt(1 - RG * RG) / np.linalg.norm(v)
grid = np.linspace(xs * 3, 0.2, 40)
vals = [(lam_max(x), x) for x in grid]
l0, x0 = max(vals)
res = minimize_scalar(lambda x: -lam_max(x), bracket=(x0 - 0.1 * abs(xs), x0, x0 + 0.1 * abs(xs)), tol=1e-7)
xi = res.x; lam = lam_max(xi)
if lam < l0: lam, xi = l0, x0
q1 = oG - (1 - lam) * xi * v / lam; q2 = oG + ((G[0] - oG) - (1 - lam) * xi * v) / lam
_, y1 = maxprog(q1); _, y2 = maxprog(q2)
d = np.linalg.norm(v); t = d + np.sqrt(1 - RG * RG); eps = (d + R - RG) / (R + t)
print(json.dumps({'m': m, 'k': k, 'X_snap': round(1 - eps, 6), 'xi_snap': round(xs, 6), 'lam_plus': round(lam, 6), 'xi_plus': round(xi, 6),
                  'slacks': [round(x, 9) for x in slack(lam, xi)[1:]],
                  'y1_bary': None, 'y1': [round(x, 9) for x in y1], 'y2': [round(x, 9) for x in y2], 'P': P.round(12).tolist()}))
