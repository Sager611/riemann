# Coloured power diagrams vs SAT colouring: fit m = 5k Voronoi cells to a sampled 5-colouring (kissat at threshold t),
# then hill-climb sites/offsets to minimise the max same-colour sample distance.
import os as _paths_os
import numpy as np, sys, json, time, ctypes
sys.path.insert(0, 'Borsuk/code')
from p6_pd import body, interior
from p6_survey import boundary, d2, cegar
specarg = sys.argv[1]; W = np.array(json.loads(sys.argv[2]), float).reshape(-1, 4); thr = float(sys.argv[3]); k = int(sys.argv[4]); seed = int(sys.argv[5])
spec = json.loads(open(specarg).read()) if specarg.endswith('.json') else json.loads(specarg)
rng = np.random.default_rng(seed); rho, P, cuts = body(spec)
if len(W): W = W * np.sqrt(rho) / np.linalg.norm(W, axis=1, keepdims=True); P = np.vstack([P, W])
C = boundary(rho, P, cuts, 6000, rng)
r = cegar(C, thr, TL=2400, rng=rng, want=True)
print(json.dumps({'sat_colouring_at': thr, 'res': r[0]}), flush=True)
if r[0] != 'COL': sys.exit()
C = np.asarray(r[4]); col = np.asarray(r[5])
print(json.dumps({'coloured_points': len(C)}), flush=True)
S = np.concatenate([boundary(rho, P, cuts, 5000, rng), interior(rho, P, cuts, 1000, rng)]).astype(np.float32); n = len(S)
lo = 0.85; I, J, DD = [], [], []
for i0 in range(0, n, 500):
    d = d2(S[i0:i0 + 500], S); a, b = np.nonzero(d >= lo * lo); m_ = (i0 + a) < b; I.append((i0 + a[m_]).astype(np.int32)); J.append(b[m_].astype(np.int32)); DD.append(np.sqrt(d[a[m_], b[m_]]))
I, J, DD = np.concatenate(I), np.concatenate(J), np.concatenate(DD); o = np.argsort(-DD); I, J, DD = np.ascontiguousarray(I[o]), np.ascontiguousarray(J[o]), DD[o]
lib_c = ctypes.CDLL((_paths_os.environ.get('RIEMANN_PATH_D7B91EE370', 'input-d7b91ee370.dylib'))); lib_c.worst_pd.restype = ctypes.c_long
P_ = lambda a: a.ctypes.data_as(ctypes.c_void_p); S = np.ascontiguousarray(S); alive = np.ones(n, np.uint8); lab = np.zeros(n, np.uint8)
def val(G, c, cl):
    G = np.ascontiguousarray(G, dtype=np.float64); c = np.ascontiguousarray(c, dtype=np.float64); cl = np.ascontiguousarray(cl, dtype=np.int32)
    kk = lib_c.worst_pd(ctypes.c_int(n), P_(S), ctypes.c_int(len(G)), P_(G), P_(c), P_(cl), P_(alive), ctypes.c_long(len(I)), P_(I), P_(J), P_(lab))
    return float(DD[kk]) if kk >= 0 else lo
# k-means per colour class
sites, cols = [], []
for j in range(5):
    X = C[col == j]
    if len(X) == 0: continue
    cen = X[rng.choice(len(X), min(k, len(X)), replace=False)]
    for it in range(30):
        a = np.argmin(d2(X, cen), 1); cen = np.array([X[a == i].mean(0) if (a == i).any() else cen[i] for i in range(len(cen))])
    sites += list(cen); cols += [j] * len(cen)
sites = np.array(sites); cols = np.array(cols)
G = sites.copy(); c = -0.5 * (sites ** 2).sum(1)
v0 = val(G, c, cols); print(json.dumps({'cells': len(G), 'voronoi_fit': round(v0, 4)}), flush=True)
z = np.r_[G.ravel(), c]; f = v0; sig = np.full(len(z), 0.02)
for it in range(3000):
    Z = z[None] + sig[None] * rng.normal(size=(8, len(z))) * (rng.random(size=(8, len(z))) < 0.15)
    fs = [val(q[:4 * len(G)].reshape(-1, 4), q[4 * len(G):], cols) for q in Z]; o_ = int(np.argmin(fs))
    if fs[o_] < f: z, f = Z[o_], fs[o_]
    else: sig *= 0.998
    if it % 500 == 499: print(json.dumps({'it': it, 'value': round(f, 4)}), flush=True)
print(json.dumps({'final_coloured_power_diagram': round(f, 4), 'cells': len(G)}), flush=True)
