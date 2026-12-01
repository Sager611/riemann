"""Q1 search: K points on S^2 with pairwise angle <= D (degrees) such that EVERY point is bad (max azimuth gap of the
others around it <= 90 deg).  Stochastic local search on
  F = sum_i max(0, maxgap_i - 90)^2 + LAM * sum_{i<j} max(0, cosD - <v_i,v_j>)^2 .
F = 0 (within 1e-9, exact feasibility re-checked) means Q1 FAILS at diameter D.  Usage: q1_anneal.py K D RESTARTS SEED STEPS"""
import sys, json, numpy as np
K, D, RS, seed, STEPS = int(sys.argv[1]), float(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5])
rng = np.random.default_rng(seed); cD = np.cos(np.radians(D)); LAM = 1e4
def nrm(V): return V / np.linalg.norm(V, axis=-1, keepdims=True)
def maxgap_i(V, i):
    v = V[i]; W = np.delete(V, i, 0); P = W - np.outer(W @ v, v)
    a = np.array([1.0, 0, 0]) if abs(v[0]) < 0.9 else np.array([0, 1.0, 0])
    e1 = a - (a @ v) * v; e1 /= np.linalg.norm(e1); e2 = np.cross(v, e1)
    ang = np.sort(np.degrees(np.arctan2(P @ e2, P @ e1)) % 360)
    return float(np.max(np.diff(np.r_[ang, ang[0] + 360])))
def F(V):
    g = np.array([maxgap_i(V, i) for i in range(len(V))])
    G = V @ V.T; iu = np.triu_indices(len(V), 1)
    return float(np.sum(np.maximum(g - 90, 0) ** 2) + LAM * np.sum(np.maximum(cD - G[iu], 0) ** 2)), g
best = (1e18, None)
for r in range(RS):
    V = nrm(rng.normal(size=(K, 3))); f, g = F(V); step = 0.3
    for it in range(STEPS):
        i = int(rng.integers(K)); Vn = V.copy(); Vn[i] = nrm(V[i] + step * rng.normal(size=3))
        fn, gn = F(Vn)
        if fn <= f: V, f, g = Vn, fn, gn
        if it % 2000 == 1999: step = max(step * 0.7, 1e-4)
        if f < 1e-12: break
    if f < best[0]: best = (f, V)
V = best[1]; f, g = F(V); G = V @ V.T; np.fill_diagonal(G, 1)
out = {'K': K, 'D': D, 'F': f, 'maxgap_max': round(float(g.max()), 4), 'diam': round(float(np.degrees(np.arccos(np.clip(G.min(), -1, 1)))), 3)}
if f < 1e-9: np.save('Borsuk/agents/sph/out/q1bad_K%d_D%g_s%d.npy' % (K, D, seed), V)
print(json.dumps(out), flush=True)
