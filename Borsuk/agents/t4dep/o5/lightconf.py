"""lightconf.py (agent t4dep): five-contact configurations with ONE LIGHT contact (barycentric weight LAM_E, e.g. 1e-3) that is NOT near
another contact (all contact distances in [DMIN, 0.99]): the configuration is close to a four-contact (Open4-type) configuration plus an
extra sphere point, so SEP-1c anchors a colour at a nearly weightless contact.  Contacts on S(0, sqrt r) with sum lam_a p_a = 0 for the
prescribed weights lam = ((1 - LAM_E)/4 * (1 + jitter), ..., LAM_E).  SLSQP feasibility from random starts.
Usage: lightconf.py r LAM_E DMIN SEED OUT.json"""
import sys, json
import numpy as np
from scipy.optimize import minimize
r, LE, DMIN, SEED, OUT = float(sys.argv[1]), float(sys.argv[2]), float(sys.argv[3]), int(sys.argv[4]), sys.argv[5]
rng = np.random.default_rng(SEED); R = np.sqrt(r)
w = (1 - LE) / 4 * (1 + 0.3 * rng.uniform(-1, 1, 4)); w = w / w.sum() * (1 - LE); lam = np.r_[w, LE]
def eq(z):
    P = z.reshape(5, 4); return np.r_[(P ** 2).sum(1) - r, lam @ P]
def ineq(z):
    P = z.reshape(5, 4); D2 = ((P[:, None] - P[None]) ** 2).sum(2)[np.triu_indices(5, 1)]
    return np.r_[0.99 ** 2 - D2, D2 - DMIN ** 2]
best = None
for st in range(200):
    P0 = rng.normal(size=(5, 4)); P0 = R * P0 / np.linalg.norm(P0, axis=1, keepdims=True)
    res = minimize(lambda z: 0.0, P0.ravel(), method='SLSQP', constraints=[{'type': 'eq', 'fun': eq}, {'type': 'ineq', 'fun': ineq}], options={'maxiter': 500})
    if np.abs(eq(res.x)).max() < 1e-10 and ineq(res.x).min() > -1e-10: best = res.x.reshape(5, 4); break
assert best is not None, 'no feasible configuration'
P = R * best / np.linalg.norm(best, axis=1, keepdims=True)
L = np.linalg.solve(np.vstack([P.T, np.ones(5)]), np.r_[np.zeros(4), 1.0]); D = np.sqrt(((P[:, None] - P[None]) ** 2).sum(2))
print('r %.4f weights %s contact distances %.3f..%.3f' % (r, np.round(L, 5), D[np.triu_indices(5, 1)].min(), D.max()))
assert L.min() > 0
json.dump({'P': P.tolist(), 'r': r, 'lam': L.tolist(), 'dmin': float(D[np.triu_indices(5, 1)].min())}, open(OUT, 'w'))
