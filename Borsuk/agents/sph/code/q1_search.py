"""Q1: finite V on S^2 such that EVERY v in V is bad (azimuths of V-{v} around v hit every half-open quarter, i.e. max
azimuth gap <= 90 deg).  Minimise the angular diameter of V over such configurations (penalty method + random restarts).
Usage: q1_search.py K RESTARTS SEED"""
import sys, json, numpy as np
from scipy.optimize import minimize
K, RS, seed = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3])
rng = np.random.default_rng(seed)
def nrm(V): return V / np.linalg.norm(V, axis=-1, keepdims=True)
def gaps(V):
    out = []
    for i in range(len(V)):
        v = V[i]; W = np.delete(V, i, 0)
        P = W - np.outer(W @ v, v)
        a = np.array([1.0, 0, 0]) if abs(v[0]) < 0.9 else np.array([0, 1.0, 0])
        e1 = a - (a @ v) * v; e1 /= np.linalg.norm(e1); e2 = np.cross(v, e1)
        ang = np.sort(np.degrees(np.arctan2(P @ e2, P @ e1)) % 360)
        d = np.diff(np.r_[ang, ang[0] + 360]); out.append(d.max())
    return np.array(out)
def diam(V):
    G = V @ V.T; return np.degrees(np.arccos(np.clip(G.min(), -1, 1)))
def obj(z, lam):
    V = nrm(z.reshape(K, 3)); g = gaps(V)
    return diam(V) + lam * np.sum(np.maximum(g - 90, 0) ** 2)
best = (999, None)
for r in range(RS):
    z = nrm(rng.normal(size=(K, 3))).ravel()
    for lam in (0.1, 1, 10, 100):
        res = minimize(obj, z, args=(lam,), method='Nelder-Mead', options={'maxiter': 6000, 'xatol': 1e-6, 'fatol': 1e-8})
        z = res.x
    V = nrm(z.reshape(K, 3)); g = gaps(V)
    if g.max() <= 90 + 1e-3 and diam(V) < best[0]:
        best = (diam(V), V)
out = {'K': K, 'best_diam': None if best[1] is None else round(float(best[0]), 3)}
if best[1] is not None:
    np.save('Borsuk/agents/sph/out/q1_K%d_s%d.npy' % (K, seed), best[1]); out['maxgap'] = round(float(gaps(best[1]).max()), 3)
print(json.dumps(out), flush=True)
