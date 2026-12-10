# 5-cell (and m-cell coloured) affine-argmax partitions optimised from the best regular fan, hinge objective.
import os as _paths_os
import numpy as np, sys, json, time, ctypes
sys.path.insert(0, 'Borsuk/code')
from p6_pd import body, interior
from p6_survey import boundary, d2
from p6_cones import rot, SIMP
specarg = sys.argv[1]; W = np.array(json.loads(sys.argv[2]), float).reshape(-1, 4); seed = int(sys.argv[3]); msub = int(sys.argv[4])
spec = json.loads(open(specarg).read()) if specarg.endswith('.json') else json.loads(specarg)
rng = np.random.default_rng(seed); rho, P, cuts = body(spec)
if len(W): W = W * np.sqrt(rho) / np.linalg.norm(W, axis=1, keepdims=True); P = np.vstack([P, W])
S = np.concatenate([boundary(rho, P, cuts, 4000, rng), interior(rho, P, cuts, 800, rng)]).astype(np.float32); n = len(S)
lo = 0.85; I, J, DD = [], [], []
for i0 in range(0, n, 500):
    d = d2(S[i0:i0 + 500], S); a, b = np.nonzero(d >= lo * lo); m_ = (i0 + a) < b; I.append((i0 + a[m_]).astype(np.int32)); J.append(b[m_].astype(np.int32)); DD.append(np.sqrt(d[a[m_], b[m_]]))
I, J, DD = np.concatenate(I), np.concatenate(J), np.concatenate(DD); o = np.argsort(-DD); I, J, DD = np.ascontiguousarray(I[o]), np.ascontiguousarray(J[o]), np.ascontiguousarray(DD[o].astype(np.float32))
L = ctypes.CDLL((_paths_os.environ.get('RIEMANN_PATH_D7B91EE370', 'input-d7b91ee370.dylib'))); L.worst_pd.restype = ctypes.c_long; L.hinge_pd.restype = ctypes.c_double
P_ = lambda a: a.ctypes.data_as(ctypes.c_void_p); S = np.ascontiguousarray(S); alive = np.ones(n, np.uint8); lab = np.zeros(n, np.uint8)
def worst(G, c, col):
    G = np.ascontiguousarray(G, dtype=np.float64); c = np.ascontiguousarray(c, dtype=np.float64); col = np.ascontiguousarray(col, dtype=np.int32)
    k = L.worst_pd(ctypes.c_int(n), P_(S), ctypes.c_int(len(G)), P_(G), P_(c), P_(col), P_(alive), ctypes.c_long(len(I)), P_(I), P_(J), P_(lab))
    return float(DD[k]) if k >= 0 else lo
def hinge(G, c, col, thr):
    G = np.ascontiguousarray(G, dtype=np.float64); c = np.ascontiguousarray(c, dtype=np.float64); col = np.ascontiguousarray(col, dtype=np.int32)
    return L.hinge_pd(ctypes.c_int(n), P_(S), ctypes.c_int(len(G)), P_(G), P_(c), P_(col), P_(alive), ctypes.c_long(len(I)), P_(I), P_(J), P_(DD), ctypes.c_double(thr), P_(lab))
# best regular fan (as affine argmax: G = E, c = -E.c)
best = (9, None)
for s in range(6):
    z = np.r_[rng.uniform(-np.pi, np.pi, 6), np.zeros(4)]; sig = np.r_[np.full(6, 0.3), np.full(4, 0.03)]
    mk = lambda q: (SIMP @ rot(q[:6]).T, -(SIMP @ rot(q[:6]).T) @ q[6:])
    f = worst(*mk(z), np.arange(5))
    for it in range(300):
        Z = z[None] + sig[None] * rng.normal(size=(8, 10)); fs = [worst(*mk(q), np.arange(5)) for q in Z]; o_ = int(np.argmin(fs))
        if fs[o_] < f: z, f = Z[o_], fs[o_]
        else: sig *= 0.95
        if sig[0] < 1e-3: break
    if f < best[0]: best = (f, z)
print(json.dumps({'regular_fan': round(best[0], 4)}), flush=True)
G0, c0 = mk(best[1]); col = np.arange(5)
if msub > 1:   # split each cell into msub sub-cells (perturbed copies), same colour
    G0 = np.repeat(G0, msub, 0) + 0.02 * rng.normal(size=(5 * msub, 4)); c0 = np.repeat(c0, msub) + 0.005 * rng.normal(size=5 * msub); col = np.repeat(np.arange(5), msub)
cur = worst(G0, c0, col); G, c = G0.copy(), c0.copy()
for stage in range(8):
    thr = cur - 0.02; h = hinge(G, c, col, thr); sig = 0.03
    for it in range(400):
        Gq = G + sig * rng.normal(size=G.shape) * (rng.random(G.shape) < 0.3); cq = c + 0.3 * sig * rng.normal(size=c.shape) * (rng.random(c.shape) < 0.3)
        hq = hinge(Gq, cq, col, thr)
        if hq < h: G, c, h = Gq, cq, hq
        else: sig *= 0.995
    cur = worst(G, c, col); print(json.dumps({'stage': stage, 'cells': len(G), 'value': round(cur, 4)}), flush=True)
