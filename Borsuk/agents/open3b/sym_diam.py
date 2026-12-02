"""sym_diam.py - diameters of the cells of the FIXED symmetric fan F_sym(alpha, 0) intersected with Omega_3 (r = 1/3), and the far pairs
(open3b).  Multi-start SLSQP maximising |x - y|^2 over x, y in Omega_3 in one closed cell.  Usage: sym_diam.py ALPHA NSTART"""
import sys; sys.path.insert(0, 'Borsuk/agents/open3b')
import numpy as np, c3b
from scipy.optimize import minimize
from sym_fan import frame
al = float(sys.argv[1]); NS = int(sys.argv[2]); V = frame(al, 0.0); rng = np.random.default_rng(1)
P = c3b.P if hasattr(c3b, 'P') else None
R = 1 / np.sqrt(3); th = np.deg2rad([90, 210, 330]); P = R * np.c_[np.cos(th), np.sin(th), np.zeros(3), np.zeros(3)]
def om(z):  # Omega_3 constraints >= 0
    return np.r_[R * R - z @ z, 1 - np.sum((P - z) ** 2, 1)]
def desc(z):
    w, b = z[:2], z[2:]; return f"|x| {np.linalg.norm(z):.4f} w-ang {np.degrees(np.arctan2(w[1], w[0])):7.2f} |w| {np.linalg.norm(w):.4f} b-ang {np.degrees(np.arctan2(b[1], b[0])):7.2f} |b| {np.linalg.norm(b):.4f}"
for k in range(5):
    G = (V[k] - V[np.arange(5) != k]).T
    best = (0, None)
    for s in range(NS):
        z0 = rng.normal(size=8) * 0.4
        cons = [{'type': 'ineq', 'fun': lambda v: om(v[:4])}, {'type': 'ineq', 'fun': lambda v: om(v[4:])},
                {'type': 'ineq', 'fun': lambda v: v[:4] @ G}, {'type': 'ineq', 'fun': lambda v: v[4:] @ G}]
        res = minimize(lambda v: -np.sum((v[:4] - v[4:]) ** 2), z0, method='SLSQP', constraints=cons, options={'maxiter': 500, 'ftol': 1e-12})
        v = res.x
        if all(np.all(c['fun'](v) >= -1e-8) for c in cons) and -res.fun > best[0]: best = (-res.fun, v)
    d = np.sqrt(best[0]); x, y = best[1][:4], best[1][4:]
    print(f"cell {k}: diam {d:.5f}\n   x {desc(x)}\n   y {desc(y)}  angle {np.degrees(np.arccos(x @ y / np.linalg.norm(x) / np.linalg.norm(y))):.2f}", flush=True)
