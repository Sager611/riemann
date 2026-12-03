"""c1wit.py (agent sep4): print the worst same-cell slab pair (C1 witness) for one configuration/cell, in coordinates (V-part, t)."""
import sys, json
import numpy as np
from scipy.optimize import minimize
T = 0.99; f = sys.argv[1]; a = int(sys.argv[2]); DB = 1e-4
J = json.load(open(f)); P = np.array(J['P'], float)[:4]; r = float(J['r']); Vt = np.linalg.svd(P)[2]; N = Vt[3]
beta = np.sqrt(r - T * T / 4) + DB
omega = lambda x: np.r_[r - x @ x, 1 - ((x - P) ** 2).sum(1)]
cell = lambda x: np.array([x @ P[a] - x @ P[b] for b in range(4) if b != a])
def cons(w):
    x, y = w[:4], w[4:]
    return np.r_[omega(x), omega(y), 1 - (x - y) @ (x - y), beta - abs(x @ N), beta - abs(y @ N), cell(x), cell(y)]
rng = np.random.default_rng(1); best = None
for s in range(40):
    res = minimize(lambda w: -((w[:4] - w[4:]) ** 2).sum(), rng.normal(size=8) * 0.3, method='SLSQP', constraints=[{'type': 'ineq', 'fun': cons}], options={'maxiter': 600})
    if cons(res.x).min() >= -1e-9:
        d = np.sqrt(((res.x[:4] - res.x[4:]) ** 2).sum())
        if best is None or d > best[0]:
            best = (d, res.x)
d, w = best; x, y = w[:4], w[4:]
print('r', r, 'beta', beta, 'cell', a, 'dist', d)
for nm, z in (('x', x), ('y', y)):
    print(nm, 't', round(float(z @ N), 4), '|z|^2', round(float(z @ z), 4), 'dist to contacts', np.round(np.sqrt(((z - P) ** 2).sum(1)), 4), '<z,p_b>', np.round(z @ P.T, 4))
print('contact distances', np.round(np.sqrt(((P[:, None] - P[None]) ** 2).sum(2)), 3).tolist(), 'weights', np.round(J['weights'], 3).tolist())
