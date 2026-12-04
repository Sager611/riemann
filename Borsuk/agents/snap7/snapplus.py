#!/usr/bin/env python3
"""snap7 snapplus: best homothety (SNAP+) at the regular top of row m in R^n, onto a k-face G.
Contacts p_1..p_m: unit regular simplex centred at o = 0, R^2 = top(m). G = {p_1..p_k}, o_G its centroid, e = (o - o_G)/|o - o_G|.
Homothety sigma(x) = z + lam (x - z), centre z = o_G + zeta e. Omega = B(o, R) cap_i B(p_i, 1) contains every row-m set at r = top(m).
Need (i) sigma(Omega) in B(o_G, R_G), (ii) |p - sigma(x)| <= 1 for p in G, x in Omega. Each is 'Omega in a ball B(q, rho)':
max_{x in Omega} |x - q|^2 = max_{y in Omega cap span Delta} min( R^2 + |q|^2 - 2<y,q>, 1 + |q|^2 - R^2 + 2<y, p_i - q> )  (n >= m: a free
orthogonal direction exists), a CONCAVE maximisation (solved by SLSQP; numerical). Then J = (sigma(K) cup G)/diam is in row k at r_J = top(k)
and t(K) <= t(J)/lam. Output: best lam (numerical) vs SNAP's X_{m->k}. Usage: snapplus.py m k"""
import sys, numpy as np
from scipy.optimize import minimize, brentq
m, k = int(sys.argv[1]), int(sys.argv[2])
r = (m - 1) / (2 * m); R = np.sqrt(r)
E = np.eye(m) - 1.0 / m; U, s, Vt = np.linalg.svd(E); P = U[:, :m - 1] * s[:m - 1]; P *= R / np.linalg.norm(P, axis=1)[:, None]
G = P[:k]; oG = G.mean(0); dG = np.linalg.norm(oG); e = -oG / dG; RG = np.sqrt(r - dG * dG)
def maxdist2(q):
    """max over Omega of |x - q|^2 (concave program in y in span Delta = R^{m-1})"""
    def negf(z): return -z[-1]
    cons = [{'type': 'ineq', 'fun': lambda z: R * R + q @ q - 2 * z[:-1] @ q - z[-1]},
            {'type': 'ineq', 'fun': lambda z: 1 + q @ q - R * R + 2 * (P - q) @ z[:-1] - z[-1]},
            {'type': 'ineq', 'fun': lambda z: R * R - z[:-1] @ z[:-1]},
            {'type': 'ineq', 'fun': lambda z: 1 - ((P - z[:-1]) ** 2).sum(1)}]
    best = -np.inf
    for y0 in [np.zeros(m - 1), -0.3 * q / max(np.linalg.norm(q), 1e-9), 0.3 * q / max(np.linalg.norm(q), 1e-9)]:
        res = minimize(negf, np.r_[y0, 0.0], constraints=cons, method='SLSQP', options={'maxiter': 500, 'ftol': 1e-14})
        y = res.x[:-1]
        if R * R - y @ y >= -1e-10 and (1 - ((P - y) ** 2).sum(1)).min() >= -1e-10:
            v = min(R * R + q @ q - 2 * y @ q, (1 + q @ q - R * R + 2 * (P - q) @ y).min())
            best = max(best, v)
    return best
def feasible(lam, zeta):
    z = oG + zeta * e
    q1 = z + (oG - z) / lam                                  # (i): Omega in B(q1, RG/lam)
    if maxdist2(q1) > (RG / lam) ** 2 + 1e-12: return False
    q2 = z + (G[0] - z) / lam                                # (ii) for p = p_1 (all p in G equivalent by symmetry)
    return maxdist2(q2) <= 1 / lam ** 2 + 1e-12
def best_lam():
    lo = 0.5; best = (None, None)
    for zeta in np.r_[-np.geomspace(0.05, 50, 60)]:
        # bisection on lam for this zeta
        a, b = lo, 1.0
        if not feasible(a, zeta): continue
        for _ in range(40):
            c = (a + b) / 2
            if feasible(c, zeta): a = c
            else: b = c
        if best[0] is None or a > best[0]: best = (a, zeta)
    return best
t = dG + np.sqrt(1 - RG * RG); eps = (dG + R - RG) / (R + t)
lam, zeta = best_lam()
print('m=%d k=%d: SNAP X = %.6f (zeta_SNAP = %.4f) | SNAP+ best lam = %.6f at zeta = %.4f | necessary bound sqrt(top(k)/top(m)) = %.6f' % (
    m, k, 1 - eps, -np.sqrt(1 - RG * RG), lam, zeta, np.sqrt(((k - 1) / (2 * k)) / r)))
