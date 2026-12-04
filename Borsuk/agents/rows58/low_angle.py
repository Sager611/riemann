#!/usr/bin/env python3
"""rows58: falsification of the max-angle claim for the Voronoi cone of a vertex of a regular n-simplex.
Cone C_0 = {z in R^n : <z,v_0> >= <z,v_j> for all j} (v_j unit vertices of a regular simplex centred at 0).
Coordinates: z = -P p, p in R^n_{>=0} (generators w_a = -v_a), Gram M = I - J/N (up to the factor N/n), N = n + 1.
cos(z, z') = p^T M p' / sqrt(p^T M p * p'^T M p').
Claim: min cos = -max_{1<=k<=n-1} sqrt(k(n-k)/((k+1)(n-k+1))).
Usage: low_angle.py n STARTS SEED"""
import sys, json, math
import numpy as np
from scipy.optimize import minimize

n, NS, seed = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3])
N = n + 1
M = np.eye(n) - np.ones((n, n)) / N
rng = np.random.default_rng(seed)

def cosf(z):
    p, q = z[:n], z[n:]
    a, b, c = p @ M @ p, q @ M @ q, p @ M @ q
    return c / math.sqrt(a * b)

def grad(z):
    p, q = z[:n], z[n:]
    a, b, c = p @ M @ p, q @ M @ q, p @ M @ q
    s = math.sqrt(a * b)
    gp = (M @ q) / s - c * (M @ p) / (a * s)
    gq = (M @ p) / s - c * (M @ q) / (b * s)
    return np.r_[gp, gq]

cand = -max(math.sqrt(k * (n - k) / ((k + 1) * (n - k + 1))) for k in range(1, n))
best = 1.0; bestz = None; vals = []
for st in range(NS):
    mode = st % 3
    if mode == 0:
        z0 = rng.random(2 * n)
    elif mode == 1:
        z0 = rng.random(2 * n) * (rng.random(2 * n) < 0.5)
    else:
        z0 = rng.exponential(size=2 * n) ** 3
    z0 = np.clip(z0, 1e-6, None)
    z0[:n] /= z0[:n].max(); z0[n:] /= z0[n:].max()
    r = minimize(cosf, z0, jac=grad, method='L-BFGS-B', bounds=[(0, 1)] * (2 * n), options={'ftol': 1e-15, 'gtol': 1e-12, 'maxiter': 10000})
    v = cosf(r.x); vals.append(v)
    if v < best: best, bestz = v, r.x.copy()
vals = np.array(vals)
u, cnt = np.unique(np.round(vals, 7), return_counts=True)
p, q = bestz[:n], bestz[n:]
out = {'n': n, 'starts': NS, 'min_cos_found': best, 'candidate': cand, 'diff(found-cand)': best - cand,
       'angle_deg_found': math.degrees(math.acos(best)), 'r0_candidate': 1 / (2 * (1 - cand)),
       'distinct_local_values(lowest 6)': [[float(x), int(c)] for x, c in zip(u[:6], cnt[:6])],
       'argmin_p': np.round(p / p.max(), 4).tolist(), 'argmin_q': np.round(q / q.max(), 4).tolist()}
print(json.dumps(out))
