"""bulkmap.py — sample five-contact configurations at fixed r; report d = dist(o, ∂Δ), lam_min, contact-cell value,
powd:beta values and (optionally) optimised power weights. NUMERICAL. Usage: bulkmap.py r N seed [opt]"""
import numpy as np, sys, json, itertools, time
sys.path.insert(0, '.')
from geom5 import *
from fd import cells_diam
from scipy.optimize import minimize
def sample_configs(r, n, rng, batch=200000):
    R = np.sqrt(r); out = []
    while len(out) < n:
        Z = rng.normal(size=(batch, 5, 4)); Z /= np.linalg.norm(Z, axis=2, keepdims=True); Z *= R
        G = np.einsum('nai,nbi->nab', Z, Z); q = 2 * r - 2 * G
        ok = (q.max(axis=(1, 2)) <= 1.0)
        Z = Z[ok]
        for P in Z:
            lam = bary0(P)
            if lam.min() > 0: out.append(P)
            if len(out) >= n: break
    return out
FACES = [f for k in (2, 3, 4) for f in itertools.combinations(range(5), k)]
def dist_boundary(P):
    best = (np.inf, None)
    for F in FACES:
        X = P[list(F)]; k = len(F)
        # minimise |sum mu_a X_a| s.t. sum mu = 1 (affine projection of 0)
        M = np.vstack([np.hstack([2 * X @ X.T, np.ones((k, 1))]), np.r_[np.ones(k), 0]])
        sol = np.linalg.solve(M, np.r_[np.zeros(k), 1.0]); mu = sol[:k]
        if mu.min() >= -1e-12:
            d = np.linalg.norm(mu @ X)
            if d < best[0]: best = (d, F)
    return best
def powd_w(P, beta):
    Q = ((P[:, None] - P[None]) ** 2).sum(2); S = 1 - Q; np.fill_diagonal(S, 0); return beta * S.sum(1)
if __name__ == '__main__':
    r = float(sys.argv[1]); N = int(sys.argv[2]); seed = int(sys.argv[3]); opt = len(sys.argv) > 4
    rng = np.random.default_rng(seed); t0 = time.time()
    for P in sample_configs(r, N, rng):
        lam = bary0(P); d, F = dist_boundary(P)
        rec = {'r': r, 'lam': np.round(lam, 5).tolist(), 'd': round(d, 5), 'face': F}
        w, _ = cells_diam(P, r, contact_cells(P), nstart=10, iters=20, seed=3); rec['cc'] = round(float(w.max()), 5)
        for beta in (0.15, 0.25, 0.35):
            w, _ = cells_diam(P, r, power_cells(P, powd_w(P, beta)), nstart=10, iters=20, seed=3); rec[f'pd{beta}'] = round(float(w.max()), 5)
        if opt:
            f = lambda z: cells_diam(P, r, power_cells(P, np.r_[0.0, z]), nstart=8, iters=15, seed=5)[0].max()
            z0 = powd_w(P, 0.25); z0 = (z0 - z0[0])[1:]
            res = minimize(f, z0, method='Nelder-Mead', options={'maxfev': 300, 'initial_simplex': np.vstack([z0, z0 + 0.02 * np.eye(4)])})
            w, _ = cells_diam(P, r, power_cells(P, np.r_[0.0, res.x]), nstart=24, iters=25, seed=11); rec['popt'] = round(float(w.max()), 5)
            rec['wopt'] = np.round(np.r_[0.0, res.x], 5).tolist()
        rec['P'] = np.round(P, 8).tolist()
        print(json.dumps(rec), flush=True)
    print(json.dumps({'done': True, 'sec': round(time.time() - t0, 1)}))
