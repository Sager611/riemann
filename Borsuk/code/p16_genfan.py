# Regular vs general fans (5 arbitrary directions E_j + apex c; cones argmax <x - c, E_j>) on an outer body with witnesses.
import os as _paths_os
import numpy as np, sys, json, time, ctypes
sys.path.insert(0, 'Borsuk/code')
from p6_pd import body, interior
from p6_survey import boundary, d2
from p6_cones import rot, SIMP
specarg = sys.argv[1]; W = np.array(json.loads(sys.argv[2]), float).reshape(-1, 4); seed = int(sys.argv[3]); renorm = len(sys.argv) > 4 and sys.argv[4] == 'renorm'
spec = json.loads(open(specarg).read()) if specarg.endswith('.json') else json.loads(specarg)
rng = np.random.default_rng(seed); rho, P, cuts = body(spec)
if len(W) and renorm: W = W * np.sqrt(rho) / np.linalg.norm(W, axis=1, keepdims=True)
Pall = np.vstack([P, W]) if len(W) else P
S = np.concatenate([boundary(rho, Pall, cuts, 4000, rng), interior(rho, Pall, cuts, 800, rng)]).astype(np.float32); n = len(S)
lo = 0.85; I, J, DD = [], [], []
for i0 in range(0, n, 500):
    d = d2(S[i0:i0 + 500], S); a, b = np.nonzero(d >= lo * lo); m = (i0 + a) < b; I.append((i0 + a[m]).astype(np.int32)); J.append(b[m].astype(np.int32)); DD.append(np.sqrt(d[a[m], b[m]]))
I, J, DD = np.concatenate(I), np.concatenate(J), np.concatenate(DD); o = np.argsort(-DD); I, J, DD = np.ascontiguousarray(I[o]), np.ascontiguousarray(J[o]), DD[o]
lib_c = ctypes.CDLL((_paths_os.environ.get('RIEMANN_PATH_D7B91EE370', 'input-d7b91ee370.dylib'))); lib_c.worst.restype = ctypes.c_long
P_ = lambda a: a.ctypes.data_as(ctypes.c_void_p); S = np.ascontiguousarray(S); alive = np.ones(n, np.uint8); lab = np.zeros(n, np.uint8)
def phiE(E, c):
    E = np.ascontiguousarray(E, dtype=np.float64); c = np.ascontiguousarray(c, dtype=np.float64)
    k = lib_c.worst(ctypes.c_int(n), P_(S), P_(E), P_(c), P_(alive), ctypes.c_long(len(I)), P_(I), P_(J), P_(lab))
    return float(DD[k]) if k >= 0 else lo
def opt(z, f, sig, iters, make):
    for it in range(iters):
        Z = z[None] + sig[None] * rng.normal(size=(10, len(z))); fs = [f(make(q)) for q in Z]; o = int(np.argmin(fs))
        cur = f(make(z))
        if fs[o] < cur: z = Z[o]
        else: sig = sig * 0.95
        if sig.max() < 5e-4: break
    return z
best_reg = (9, None)
for s in range(6):
    z = np.r_[rng.uniform(-np.pi, np.pi, 6), np.zeros(4)]
    z = opt(z, lambda ec: phiE(*ec), np.r_[np.full(6, 0.3), np.full(4, 0.03)], 300, lambda q: (SIMP @ rot(q[:6]).T, q[6:]))
    v = phiE(SIMP @ rot(z[:6]).T, z[6:])
    if v < best_reg[0]: best_reg = (v, z)
print(json.dumps({'regular_fan': round(best_reg[0], 4)}), flush=True)
z = best_reg[1]; E0 = SIMP @ rot(z[:6]).T; g = np.r_[E0.ravel(), z[6:]]
mk = lambda q: (q[:20].reshape(5, 4), q[20:])
best_gen = best_reg[0]
for rnd in range(4):
    g = opt(g, lambda ec: phiE(*ec), np.r_[np.full(20, 0.05), np.full(4, 0.02)], 600, mk)
    best_gen = min(best_gen, phiE(*mk(g)))
    print(json.dumps({'general_fan_round': rnd, 'value': round(best_gen, 4)}), flush=True)
