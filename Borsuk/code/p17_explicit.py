# Explicit 5-partition of S^3: regular-simplex Voronoi cells with the 10 edge-midpoint regions reassigned
# (edge {k,k+1} -> cell k+3, edge {k,k+2} -> cell k+4, indices mod 5).  15 weighted sites, label = argmax <x,s> + w_s.
import os as _paths_os
import numpy as np, json, sys
rng = np.random.default_rng(int(sys.argv[1]) if len(sys.argv) > 1 else 0)
E = np.eye(5) - 0.2; E = E @ np.linalg.svd(E)[2][:4].T; E /= np.linalg.norm(E, axis=1, keepdims=True)   # regular simplex in R^4
sites, cols = list(E), list(range(5))
edges = []
for k in range(5):
    for dlt, tgt in ((1, 3), (2, 4)):
        m, l = k, (k + dlt) % 5; M = -(E[m] + E[l]); M /= np.linalg.norm(M); sites.append(M); cols.append((k + tgt) % 5); edges.append((m, l, (k + tgt) % 5))
S0 = np.array(sites); cols = np.array(cols)
N = 60000; X = rng.normal(size=(N, 4)); X /= np.linalg.norm(X, axis=1, keepdims=True)
def maxangle(S, w):
    lab = cols[np.argmax(X @ S.T + w[None], 1)]; worst = 0
    for j in range(5):
        Y = X[lab == j]
        if len(Y) < 2: return 180.0
        # max angle via extreme pairs: check all pairs among a subsample of extreme points (min over Gram) in chunks
        g = 1.0
        for i0 in range(0, len(Y), 2000): g = min(g, float((Y[i0:i0 + 2000] @ Y.T).min()))
        worst = max(worst, np.degrees(np.arccos(max(-1, g))))
    return worst
print('pure simplex Voronoi:', round(maxangle(S0[:5], np.zeros(5)), 2))
best = (999, None)
for w in np.linspace(-0.59, -0.33, 14):
    ww = np.r_[np.zeros(5), np.full(10, w)]; v = maxangle(S0, ww)
    print('edge weight', round(w, 3), 'max angle', round(v, 2), flush=True)
    if v < best[0]: best = (v, w)
# local refinement: random perturbations of site positions and weights
S, w = S0.copy(), np.r_[np.zeros(5), np.full(10, best[1])]; f = best[0]; sig = 0.02
for it in range(300):
    S2 = S + sig * rng.normal(size=S.shape); S2 /= np.linalg.norm(S2, axis=1, keepdims=True); w2 = w + sig * rng.normal(size=w.shape)
    v = maxangle(S2, w2)
    if v < f: S, w, f = S2, w2, v
    else: sig *= 0.995
    if it % 50 == 49: print('refine', it, round(f, 3), flush=True)
np.savez((_paths_os.environ.get('RIEMANN_PATH_E8A43D8F00', 'input-e8a43d8f00.npz')), S=S, w=w, cols=cols); print('final', round(f, 3))
