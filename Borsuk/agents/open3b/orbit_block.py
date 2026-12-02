"""orbit_block.py - can a Pi-rotation-INVARIANT admissible set (union of Pi-orbits (w, rho)) be captured by the symmetric fan F_sym(alpha, .)?
(open3b)  If two orbits O1, O2 (each in Omega_3, mutually compatible: |w1-w2|^2 + (rho1+rho2)^2 <= 1) contain a pair at distance >= T in one
closed cell of F_sym(alpha, 0), then contacts + O1 + O2 blocks EVERY beta.  Maximise the in-cell distance over orbit pairs and pair phases.
Usage: orbit_block.py ALPHA NSTART"""
import sys; sys.path.insert(0, 'Borsuk/agents/open3b')
import numpy as np
from scipy.optimize import minimize
from sym_fan import frame
al = float(sys.argv[1]); NS = int(sys.argv[2]); V = frame(al, 0.0); rng = np.random.default_rng(2)
R = 1 / np.sqrt(3); th = np.deg2rad([90, 210, 330]); PW = R * np.c_[np.cos(th), np.sin(th)]
def pts(v):
    w1, w2, r1, r2, a1, a2 = v[0:2], v[2:4], v[4], v[5], v[6], v[7]
    return np.r_[w1, r1 * np.cos(a1), r1 * np.sin(a1)], np.r_[w2, r2 * np.cos(a2), r2 * np.sin(a2)], w1, w2, r1, r2
def orbcons(v):
    x, y, w1, w2, r1, r2 = pts(v)
    return np.r_[R * R - w1 @ w1 - r1 * r1, R * R - w2 @ w2 - r2 * r2, 1 - np.sum((PW - w1) ** 2, 1) - r1 * r1, 1 - np.sum((PW - w2) ** 2, 1) - r2 * r2,
                 1 - np.sum((w1 - w2) ** 2) - (r1 + r2) ** 2, 0.25 - r1 * r1, 0.25 - r2 * r2, r1, r2]
for k in range(5):
    G = (V[k] - V[np.arange(5) != k]).T; best = (0, None)
    for s in range(NS):
        v0 = np.r_[rng.normal(size=4) * 0.25, rng.uniform(0, 0.5, 2), rng.uniform(0, 2 * np.pi, 2)]
        cons = [{'type': 'ineq', 'fun': orbcons}, {'type': 'ineq', 'fun': lambda v: pts(v)[0] @ G}, {'type': 'ineq', 'fun': lambda v: pts(v)[1] @ G}]
        res = minimize(lambda v: -np.sum((pts(v)[0] - pts(v)[1]) ** 2), v0, method='SLSQP', constraints=cons, options={'maxiter': 600, 'ftol': 1e-13})
        if all(np.all(c['fun'](res.x) >= -1e-9) for c in cons) and -res.fun > best[0]: best = (-res.fun, res.x)
    x, y, w1, w2, r1, r2 = pts(best[1])
    print(f"cell {k}: max in-cell distance over compatible orbit pairs {np.sqrt(best[0]):.6f}; w1 {np.round(w1, 4)} rho1 {r1:.4f}  w2 {np.round(w2, 4)} rho2 {r2:.4f}  orbit-compat {np.sum((w1-w2)**2) + (r1+r2)**2:.6f}", flush=True)
