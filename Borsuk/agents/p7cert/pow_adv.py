#!/usr/bin/env python3
"""Adversary for power cells with weights AFFINE in the squared edges (keeps the convexity reduction):
cell 1 = {x : |x - p_1|^2 - w_1 <= |x - p_j|^2 - w_j}, w_i = KAPPA * sum_{a != i} (1 - |p_i - p_a|^2)  (defect at contact i).
Maximise |x - y| over 5-contact configurations (|p_i|^2 = rho, edges <= 1, weights lam >= LMIN) and x, y in cell 1 ∩ Omega,
Omega = B(0, sqrt rho) ∩ ⋂ B(p_j, 1).  Multistart SLSQP (numerical).  Usage: pow_adv.py RHO KAPPA NSTART SEED"""
import sys, json, numpy as np
from scipy.optimize import minimize
rho, KAP, NS, seed = float(sys.argv[1]), float(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]); LMIN = 1e-3
rng = np.random.default_rng(seed); R = np.sqrt(rho)
E = np.eye(5) - 1/5; U, s_, Vt = np.linalg.svd(E); B0 = U[:, :4] * s_[:4]; B0 /= np.linalg.norm(B0, axis=1)[:, None]
iu = np.triu_indices(5, 1)
def unpack(z): return z[:20].reshape(5, 4), z[20:25], z[25:29], z[29:33]
def weights(P):
    D2 = np.sum((P[:, None] - P[None]) ** 2, 2)
    return KAP * np.sum(1 - D2, 1) - KAP * 1.0   # diagonal term (1 - 0) removed
def cellc(P, x):
    w = weights(P)
    # |x-p1|^2 - w1 <= |x-pj|^2 - wj  <=>  2<x, p1 - pj> >= w1 - wj  (|p1| = |pj|)
    return 2 * (P[0] - P[1:]) @ x - (w[0] - w[1:])
cons = [
 {'type': 'eq', 'fun': lambda z: np.sum(unpack(z)[0] ** 2, 1) - rho},
 {'type': 'eq', 'fun': lambda z: unpack(z)[1] @ unpack(z)[0]},
 {'type': 'eq', 'fun': lambda z: np.sum(unpack(z)[1]) - 1},
 {'type': 'ineq', 'fun': lambda z: unpack(z)[1] - LMIN},
 {'type': 'ineq', 'fun': lambda z: 1 - np.sum((unpack(z)[0][:, None] - unpack(z)[0][None]) ** 2, 2)[iu]},
 {'type': 'ineq', 'fun': lambda z: np.array([rho - unpack(z)[2] @ unpack(z)[2], rho - unpack(z)[3] @ unpack(z)[3]])},
 {'type': 'ineq', 'fun': lambda z: np.r_[1 - np.sum((unpack(z)[2] - unpack(z)[0]) ** 2, 1), 1 - np.sum((unpack(z)[3] - unpack(z)[0]) ** 2, 1)]},
 {'type': 'ineq', 'fun': lambda z: np.r_[cellc(unpack(z)[0], unpack(z)[2]), cellc(unpack(z)[0], unpack(z)[3])]},
]
best = (-1, None)
for st in range(NS):
    Q, _r = np.linalg.qr(rng.normal(size=(4, 4))); P = B0 @ Q.T + rng.uniform(0, 0.3) * rng.normal(size=(5, 4)); P = R * P / np.linalg.norm(P, axis=1)[:, None]
    lam = np.full(5, 0.2); x = P[0] * rng.uniform(0, 1) + 0.15 * rng.normal(size=4); y = P[0] * rng.uniform(0, 1) + 0.15 * rng.normal(size=4)
    z0 = np.r_[P.ravel(), lam, x, y]
    res = minimize(lambda z: -np.sum((unpack(z)[2] - unpack(z)[3]) ** 2), z0, constraints=cons, method='SLSQP', options={'maxiter': 1000, 'ftol': 1e-13})
    z = res.x; viol = max(max(np.max(np.abs(c['fun'](z))) if c['type'] == 'eq' else max(0, -np.min(c['fun'](z))) for c in cons), 0)
    val = np.sqrt(max(-res.fun, 0))
    if viol < 1e-8 and val > best[0]: best = (val, z.copy())
P, lam, x, y = unpack(best[1])
ed = np.sqrt(np.sum((P[:, None] - P[None]) ** 2, 2))[iu]
print(json.dumps({'kappa': KAP, 'rho': rho, 'best': round(float(best[0]), 6), 'lam': [round(float(v), 4) for v in lam], 'edges': [round(float(v), 4) for v in sorted(ed)], 'w': [round(float(v), 4) for v in weights(P)]}))
