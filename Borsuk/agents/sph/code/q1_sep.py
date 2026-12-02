"""All-bad neighbour directions WITH separation: K points V on S^2 with pairwise angles in [psi0(theta), gamma(theta)]
(gamma: Lemma 6, psi0: from the minimum angle phi0 between points of a 6-critical configuration, Theorem B argument)
such that every point is bad (max azimuth gap of the others around it <= 90 deg).  If no such V exists for any K >= 6,
every vertex of degree >= 6 of a 6-critical configuration has a free quarter (contradiction) at this theta.
Usage: q1_sep.py THETA K RESTARTS SEED STEPS"""
import sys, json, numpy as np
TH, K, RS, seed, STEPS = float(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5])
t = np.cos(np.radians(TH)); s = np.sqrt(1 - t * t)
phi0 = 2 * np.arctan(s * np.sqrt((1 + 2 * t) / (3 + 2 * t)) / abs(t))
cpsi = (np.cos(phi0) - t * t) / (1 - t * t); cgam = t / (1 + t)
rng = np.random.default_rng(seed); LAM = 1e4
def nrm(V): return V / np.linalg.norm(V, axis=-1, keepdims=True)
def maxgap_i(V, i):
    v = V[i]; W = np.delete(V, i, 0); P = W - np.outer(W @ v, v)
    a = np.array([1.0, 0, 0]) if abs(v[0]) < 0.9 else np.array([0, 1.0, 0])
    e1 = a - (a @ v) * v; e1 /= np.linalg.norm(e1); e2 = np.cross(v, e1)
    ang = np.sort(np.degrees(np.arctan2(P @ e2, P @ e1)) % 360)
    return float(np.max(np.diff(np.r_[ang, ang[0] + 360])))
iu = np.triu_indices(K, 1)
def F(V):
    g = np.array([maxgap_i(V, i) for i in range(len(V))]); G = (V @ V.T)[iu]
    return float(np.sum(np.maximum(g - 90, 0) ** 2) + LAM * np.sum(np.maximum(cgam - G, 0) ** 2) + LAM * np.sum(np.maximum(G - cpsi, 0) ** 2)), g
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
V = best[1]; f, g = F(V); G = V @ V.T; np.fill_diagonal(G, -2); mx = G.max(); np.fill_diagonal(G, 2); mn = G.min()
print(json.dumps({'theta': TH, 'K': K, 'psi0': round(float(np.degrees(np.arccos(cpsi))), 3), 'gamma': round(float(np.degrees(np.arccos(cgam))), 3),
  'F': f, 'maxgap_max': round(float(g.max()), 3), 'minang': round(float(np.degrees(np.arccos(min(mx, 1)))), 3), 'diam': round(float(np.degrees(np.arccos(max(mn, -1)))), 3)}), flush=True)
if f < 1e-9: np.save('Borsuk/agents/sph/out/q1sep_T%g_K%d_s%d.npy' % (TH, K, seed), V)
