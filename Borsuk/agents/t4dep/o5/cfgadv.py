"""cfgadv.py (agent t4dep): CONFIGURATION adversary for Lemma TYPE3 (the threat to SEP-1c with five singleton clusters): over all
five-contact configurations with contacts pairwise >= DMIN apart (no clustering), r in [0.301, 0.3745], weights >= LMIN, maximise the
distance of a pair x, y in the type region Omega_F (F = {0,1,2}: both near-diametral to p0, p1, p2), with |x - y| <= 1.  If the maximum
reaches T, 2-list parity gadgets for SEP-1c become possible there.  Joint SLSQP over (contacts, r, x, y), multistart.
Usage: cfgadv.py T DMIN LMIN NSTART SEED [K]  (K = |F|, default 3)"""
import os as _paths_os
from tempfile import gettempdir as _paths_tmp
import sys, os, json
import numpy as np
from scipy.optimize import minimize
T, DMIN, LMIN, NST, SEED = float(sys.argv[1]), float(sys.argv[2]), float(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5])
K = int(sys.argv[6]) if len(sys.argv) > 6 else 3; F = list(range(K)); rng = np.random.default_rng(SEED)
SAME = os.environ.get('CA_SAME', '0') == '1'      # BIP test: x, y on the SAME side of span(p_0, p_1, p_2) (det signs >= 0)
def unpack(z): return z[:20].reshape(5, 4), z[20], z[21:25], z[25:29]
def lam(P): return np.linalg.solve(np.vstack([P.T, np.ones(5)]), np.r_[np.zeros(4), 1.0])
def eq(z):
    P, r, x, y = unpack(z); return (P ** 2).sum(1) - r
def ineq(z):
    P, r, x, y = unpack(z); D2 = ((P[:, None] - P[None]) ** 2).sum(2); iu = np.triu_indices(5, 1)
    try: L = lam(P)
    except np.linalg.LinAlgError: L = -np.ones(5)
    c = [D2[iu] - DMIN ** 2, 1 - D2[iu], L - LMIN, [r - 0.301, 0.3745 - r]]
    for v in (x, y): c += [[r - v @ v], 1 - ((v - P) ** 2).sum(1), ((v - P[F]) ** 2).sum(1) - T * T]
    c.append([1 - ((x - y) ** 2).sum()])
    if SAME: c += [[np.linalg.det(np.vstack([P[F], x])) * 100], [np.linalg.det(np.vstack([P[F], y])) * 100]]
    return np.concatenate([np.atleast_1d(np.asarray(a, float)) for a in c])
E = np.eye(5) - 0.2; U, S, _ = np.linalg.svd(E); V = U[:, :4] * S[:4]; V /= np.linalg.norm(V, axis=1, keepdims=True)
best = None
for st in range(NST):
    r0 = rng.uniform(0.301, 0.3745); P0 = V + rng.normal(scale=0.25, size=(5, 4)); P0 = np.sqrt(r0) * P0 / np.linalg.norm(P0, axis=1, keepdims=True)
    u = -P0[F].mean(0); u /= np.linalg.norm(u); w = rng.normal(size=4); w -= (w @ u) * u; w /= np.linalg.norm(w)
    x0 = np.sqrt(r0) * 0.9 * (0.6 * u + 0.8 * w); y0 = np.sqrt(r0) * 0.9 * (0.6 * u - 0.8 * w)
    if SAME: y0 = np.sqrt(r0) * 0.9 * (0.9 * u + 0.3 * w)
    z0 = np.r_[P0.ravel(), r0, x0, y0]
    try:
        res = minimize(lambda z: -((z[21:25] - z[25:29]) ** 2).sum(), z0, method='SLSQP', constraints=[{'type': 'eq', 'fun': eq}, {'type': 'ineq', 'fun': ineq}], options={'maxiter': 800})
    except Exception: continue
    if np.abs(eq(res.x)).max() < 1e-8 and ineq(res.x).min() > -1e-8:
        d = np.sqrt(-res.fun)
        if best is None or d > best[0]: best = (d, res.x)
P, r, x, y = unpack(best[1]); D = np.sqrt(((P[:, None] - P[None]) ** 2).sum(2))
print(json.dumps({'T': T, 'SAME_SIDE': SAME, 'DMIN': DMIN, 'LMIN': LMIN, '|F|': K, 'max_pair_distance_in_Omega_F': round(float(best[0]), 5), 'reaches_T': bool(best[0] >= T),
                  'r': round(float(r), 5), 'weights': np.round(lam(P), 4).tolist(), 'contact_dists': np.round(D[np.triu_indices(5, 1)], 4).tolist()}))
json.dump({'P': P.tolist(), 'r': float(r), 'lam': lam(P).tolist(), 'dmin': float(D[np.triu_indices(5, 1)].min())}, open((_paths_os.path.join(_paths_tmp(), 'cfgadv_%s_%s_%d.json')) % (DMIN, K, SEED), 'w'))
