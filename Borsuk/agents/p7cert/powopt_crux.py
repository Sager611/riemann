#!/usr/bin/env python3
# COPY of Borsuk/agents/crux/crux_powopt.py (agent crux), unmodified; used by p7cert on the deep R5 boundary instances (pinst/).
"""crux_powopt.py - best power-cell weights for ONE five-contact configuration (agent crux, regime R5).

Body: Omega = B(0, R) cap_j B(p_j, 1) (contacts only).  Cell i(w) = {x : <x, p_i - p_j> >= (w_j - w_i)/2 for all j}
(power diagram of the contacts with weights w, w_1 = 0).  f(w) = max_i diam(cell_i cap Omega), each diameter by multistart
SLSQP over pairs (x, y) (accurate local maxima, a lower bound of the true diameter).  Nelder-Mead over w in R^4.
Also reports f at w = -1.5 lambda (P7 power cells) and w = 0 (contact cells).
Usage: crux_powopt.py INSTANCE.json NSTART_PER_CELL SEED"""
import sys, json, numpy as np
from scipy.optimize import minimize
inst = json.load(open(sys.argv[1])); NS, seed = int(sys.argv[2]), int(sys.argv[3])
P = np.array(inst['centers'][:5], float); r = inst['r']; R = np.sqrt(r); rng = np.random.default_rng(seed)
A = np.vstack([P.T, np.ones(5)]); lam = np.linalg.solve(A, np.r_[0, 0, 0, 0, 1.0])
# sample of Omega for starting points
V = rng.uniform(-R, R, (60000, 4)); V = V[(np.sum(V ** 2, 1) <= r) & np.all(np.sum((V[:, None] - P[None]) ** 2, 2) <= 1, 1)]

def cell_diam(w, i, ns):
    cons = [{'type': 'ineq', 'fun': lambda z: np.r_[r - z[:4] @ z[:4], r - z[4:] @ z[4:], 1 - np.sum((P - z[:4]) ** 2, 1), 1 - np.sum((P - z[4:]) ** 2, 1),
                                                   [(P[i] - P[j]) @ z[:4] - (w[j] - w[i]) / 2 for j in range(5) if j != i],
                                                   [(P[i] - P[j]) @ z[4:] - (w[j] - w[i]) / 2 for j in range(5) if j != i]]}]
    inside = np.all([(V @ (P[i] - P[j])) >= (w[j] - w[i]) / 2 for j in range(5) if j != i], 0)
    S = V[inside]
    if len(S) < 2: return 0.0
    best = 0.0
    G = S[:400]; nn = np.sum(G ** 2, 1); D2 = nn[:, None] + nn[None] - 2 * G @ G.T
    order = np.dstack(np.unravel_index(np.argsort(-D2, axis=None), D2.shape))[0]
    starts = [np.r_[G[a], G[b]] for a, b in order[:ns]]
    for z0 in starts:
        res = minimize(lambda z: -np.sum((z[:4] - z[4:]) ** 2), z0, jac=lambda z: np.r_[-2 * (z[:4] - z[4:]), 2 * (z[:4] - z[4:])],
                       constraints=cons, method='SLSQP', options={'maxiter': 200, 'ftol': 1e-12})
        z = res.x
        if np.min(cons[0]['fun'](z)) > -1e-9: best = max(best, float(np.sum((z[:4] - z[4:]) ** 2)))
    return np.sqrt(best)

def f(w4, ns=NS):
    w = np.r_[0.0, w4]
    return max(cell_diam(w, i, ns) for i in range(5))

out = {'inst': sys.argv[1], 'r': r, 'lam': np.round(lam, 4).tolist()}
out['contact_cells'] = round(f(np.zeros(4)), 5)
wp7 = -1.5 * lam; out['p7_power'] = round(f(wp7[1:] - wp7[0]), 5)
best = (out['p7_power'], wp7[1:] - wp7[0])
for st in range(4):
    x0 = best[1] + (0.02 * rng.normal(size=4) if st else 0)
    res = minimize(lambda w4: f(w4, max(4, NS // 2)), x0, method='Nelder-Mead', options={'maxfev': 160, 'xatol': 1e-4, 'fatol': 1e-5})
    val = f(res.x)
    if val < best[0]: best = (val, res.x)
out['opt_power'] = round(best[0], 5); out['w_opt'] = np.round(np.r_[0, best[1]], 5).tolist()
out['cells_at_opt'] = [round(cell_diam(np.r_[0, best[1]], i, NS), 5) for i in range(5)]
print(json.dumps(out))
