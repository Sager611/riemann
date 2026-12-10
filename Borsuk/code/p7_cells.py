#!/usr/bin/env python3
"""P7 necessary test: for 5 contacts p_i on the sphere |p| = sqrt(rho) in R^4 (pairwise |p_i - p_j| <= 1, 0 in int conv),
outer body Omega = B(0, sqrt rho) cap_j B(p_j, 1), contact cones C_i = {x : <x, p_i> >= <x, p_j> for all j}.  Estimate
max_i diam(Omega cap C_i) by multistart SLSQP (a lower bound for the true maximum).  If > 1 for some admissible configuration,
the 7-point set {p_1..p_5, x, y} is a diameter-1 set (circumball B(0, sqrt rho)) on which contact cones fail.
Usage: p7_cells.py RHO NCONF NSTART SEED [PERTURB]"""
import os as _paths_os
import sys, json, numpy as np
from scipy.optimize import minimize
rho, NC, NS, seed = float(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4])
pert = float(sys.argv[5]) if len(sys.argv) > 5 else 0.3
rng = np.random.default_rng(seed); R = np.sqrt(rho)
S = np.array([[1, 1, 1, -1/np.sqrt(5) * 0 - 1], [1, -1, -1, -1], [-1, 1, -1, -1], [-1, -1, 1, -1]], float)
# regular simplex in R^4: 5 unit vectors with pairwise inner product -1/4
E = np.eye(5) - 1/5; U, s_, Vt = np.linalg.svd(E); B0 = U[:, :4] * s_[:4]; B0 /= np.linalg.norm(B0, axis=1)[:, None]
def admissible(P):
    if np.any(np.linalg.norm(P[:, None] - P[None], axis=2) > 1 + 1e-12): return None
    A = np.vstack([P.T, np.ones(5)]); lam = np.linalg.solve(A, np.r_[np.zeros(4), 1.0])
    return lam if np.all(lam > 1e-9) else None
def sample():
    for _ in range(10000):
        Q, _r = np.linalg.qr(rng.normal(size=(4, 4)))
        P = B0 @ Q.T + pert * rng.normal(size=(5, 4)); P = R * P / np.linalg.norm(P, axis=1)[:, None]
        lam = admissible(P)
        if lam is not None: return P, lam
    return None, None
def cell_diam(P, i):
    cons = [{'type': 'ineq', 'fun': (lambda z, k=k: rho - z[4*k:4*k+4] @ z[4*k:4*k+4])} for k in (0, 1)]
    for k in (0, 1):
        for j in range(5):
            cons.append({'type': 'ineq', 'fun': (lambda z, k=k, j=j: 1 - np.sum((z[4*k:4*k+4] - P[j]) ** 2))})
            if j != i: cons.append({'type': 'ineq', 'fun': (lambda z, k=k, j=j: z[4*k:4*k+4] @ (P[i] - P[j]))})
    best, arg = -1, None
    for _ in range(NS):
        z0 = np.r_[P[i] * rng.uniform(0, 1) + 0.2 * rng.normal(size=4), P[i] * rng.uniform(0, 1) + 0.2 * rng.normal(size=4)]
        res = minimize(lambda z: -np.sum((z[:4] - z[4:]) ** 2), z0, constraints=cons, method='SLSQP', options={'maxiter': 300, 'ftol': 1e-12})
        z = res.x; ok = all(c['fun'](z) >= -1e-9 for c in cons)
        if ok and -res.fun > best: best, arg = -res.fun, z.copy()
    return np.sqrt(max(best, 0)), arg
worst = (0, None)
for c in range(NC):
    P, lam = sample()
    if P is None: print(json.dumps({'rho': rho, 'note': 'no admissible sample'})); break
    ds = [cell_diam(P, i) for i in range(5)]; m = max(d for d, _ in ds)
    edges = np.linalg.norm(P[:, None] - P[None], axis=2)[np.triu_indices(5, 1)]
    rec = {'rho': rho, 'conf': c, 'maxcell': round(float(m), 5), 'min_edge': round(float(edges.min()), 4), 'max_edge': round(float(edges.max()), 4), 'lam_min': round(float(lam.min()), 4)}
    print(json.dumps(rec), flush=True)
    if m > worst[0]:
        k = int(np.argmax([d for d, _ in ds])); worst = (m, {'P': P.tolist(), 'i': k, 'xy': ds[k][1].tolist()})
json.dump(worst[1], open((_paths_os.environ.get('RIEMANN_PATH_263DD5945D', 'input-263dd5945d-%s-%d')) % (rho, seed), 'w'))
print(json.dumps({'rho': rho, 'worst_maxcell': round(float(worst[0]), 5)}))
