#!/usr/bin/env python3
"""P7 adversarial: maximise |x - y| over 5-contact configurations and pairs in one contact cone.
Variables: contacts p_1..p_5 (|p_i|^2 = rho, |p_i - p_j| <= 1), weights lam >= LMIN (sum lam p = 0, sum lam = 1), and x, y in
Omega cap C_1 (|x|^2 <= rho, |x - p_j| <= 1, <x, p_1 - p_j> >= 0).  Multistart SLSQP; prints the best value and saves the
configuration.  A value >= 1 gives (after an exact check) a diameter-1 7-point set on which contact cones fail.
Power cells: env ALPHA (default 0): cell 1 = {x : <x, p_1 - p_j> >= ALPHA (lam_j - lam_1) / 2}, i.e. weights w_i = ALPHA lam_i.
Usage: p7_adv.py RHO NSTART SEED [LMIN]"""
import os as _paths_os
import sys, os, json, numpy as np
from scipy.optimize import minimize
rho, NS, seed = float(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]); LMIN = float(sys.argv[4]) if len(sys.argv) > 4 else 1e-3
rng = np.random.default_rng(seed); R = np.sqrt(rho); ALPHA = float(os.environ.get('ALPHA', '0'))
E = np.eye(5) - 1/5; U, s_, Vt = np.linalg.svd(E); B0 = U[:, :4] * s_[:4]; B0 /= np.linalg.norm(B0, axis=1)[:, None]
iu = np.triu_indices(5, 1)
def unpack(z): return z[:20].reshape(5, 4), z[20:25], z[25:29], z[29:33]
cons = [
 {'type': 'eq', 'fun': lambda z: np.sum(unpack(z)[0] ** 2, 1) - rho},
 {'type': 'eq', 'fun': lambda z: unpack(z)[1] @ unpack(z)[0]},
 {'type': 'eq', 'fun': lambda z: np.sum(unpack(z)[1]) - 1},
 {'type': 'ineq', 'fun': lambda z: unpack(z)[1] - LMIN},
 {'type': 'ineq', 'fun': lambda z: 1 - np.sum((unpack(z)[0][:, None] - unpack(z)[0][None]) ** 2, 2)[iu]},
 {'type': 'ineq', 'fun': lambda z: np.array([rho - unpack(z)[2] @ unpack(z)[2], rho - unpack(z)[3] @ unpack(z)[3]])},
 {'type': 'ineq', 'fun': lambda z: np.r_[1 - np.sum((unpack(z)[2] - unpack(z)[0]) ** 2, 1), 1 - np.sum((unpack(z)[3] - unpack(z)[0]) ** 2, 1)]},
 {'type': 'ineq', 'fun': lambda z: np.r_[(unpack(z)[0][0] - unpack(z)[0][1:]) @ unpack(z)[2] - ALPHA * (unpack(z)[1][1:] - unpack(z)[1][0]) / 2, (unpack(z)[0][0] - unpack(z)[0][1:]) @ unpack(z)[3] - ALPHA * (unpack(z)[1][1:] - unpack(z)[1][0]) / 2]},
]
best = (-1, None)
for st in range(NS):
    Q, _r = np.linalg.qr(rng.normal(size=(4, 4))); P = B0 @ Q.T + rng.uniform(0, 0.25) * rng.normal(size=(5, 4)); P = R * P / np.linalg.norm(P, axis=1)[:, None]
    lam = np.full(5, 0.2); x = P[0] * rng.uniform(0, 1) + 0.15 * rng.normal(size=4); y = P[0] * rng.uniform(0, 1) + 0.15 * rng.normal(size=4)
    z0 = np.r_[P.ravel(), lam, x, y]
    res = minimize(lambda z: -np.sum((unpack(z)[2] - unpack(z)[3]) ** 2), z0, constraints=cons, method='SLSQP', options={'maxiter': 1000, 'ftol': 1e-13})
    z = res.x; viol = max(max(np.max(np.abs(c['fun'](z))) if c['type'] == 'eq' else max(0, -np.min(c['fun'](z))) for c in cons), 0)
    val = np.sqrt(max(-res.fun, 0))
    if viol < 1e-8 and val > best[0]: best = (val, z.copy())
P, lam, x, y = unpack(best[1])
ed = np.sqrt(np.sum((P[:, None] - P[None]) ** 2, 2))[iu]
print(json.dumps({'alpha': ALPHA, 'rho': rho, 'best': round(float(best[0]), 6), 'lam': [round(float(v), 4) for v in lam], 'edges': [round(float(v), 4) for v in sorted(ed)], 'x_norm2': round(float(x @ x), 4), 'y_norm2': round(float(y @ y), 4)}))
json.dump({'rho': rho, 'P': P.tolist(), 'lam': lam.tolist(), 'x': x.tolist(), 'y': y.tolist(), 'val': float(best[0])}, open((_paths_os.environ.get('RIEMANN_PATH_74A343B82D', 'input-74a343b82d-%s-%d-%s')) % (rho, seed, ALPHA), 'w'))
