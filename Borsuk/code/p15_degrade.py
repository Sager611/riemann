# Degradation test: best sampled fan of B(0,sqrt rho) ∩ ⋂ B(P_i,1) (i<=3) ∩ ⋂ B(Q_k, 1 + r) ∩ {x4 <= 1/2} for growing r.
import os as _paths_os
import numpy as np, sys, json, time, ctypes
sys.path.insert(0, 'Borsuk/code')
from p5_T import H_params
from p6_survey import d2
from p6_cones import rot, SIMP
u = json.loads(sys.argv[1]); Q = np.array(json.loads(sys.argv[2]), float); rs = [float(x) for x in sys.argv[3].split(',')]; seed = int(sys.argv[4])
rng = np.random.default_rng(seed); rho, P = H_params(u); Q = Q * np.sqrt(rho) / np.linalg.norm(Q, axis=1, keepdims=True)
def sample(balls, N):   # balls: list of (c, R); body = B(0, sqrt rho) ∩ balls ∩ {x4 <= 1/2}; boundary by rays from 0 + interior
    d = rng.normal(size=(N, 4)); d /= np.linalg.norm(d, axis=1, keepdims=True); s = np.full(N, np.sqrt(rho))
    for c, R in balls:
        dc = d @ c; s = np.minimum(s, dc + np.sqrt(np.maximum(dc * dc - c @ c + R * R, 0)))
    pos = d[:, 3] > 1e-12; s[pos] = np.minimum(s[pos], 0.5 / d[pos, 3])
    B = d * s[:, None] * (1 - 1e-12)
    X = rng.uniform(-1, 1, (6 * N, 4)) * np.sqrt(rho); ok = (X * X).sum(1) <= rho
    for c, R in balls: ok &= ((X - c) ** 2).sum(1) <= R * R
    ok &= X[:, 3] <= 0.5
    return np.concatenate([B, X[ok][:N // 5]]).astype(np.float32)
lib_c = ctypes.CDLL((_paths_os.environ.get('RIEMANN_PATH_D7B91EE370', 'input-d7b91ee370.dylib'))); lib_c.worst.restype = ctypes.c_long
P_ = lambda a: a.ctypes.data_as(ctypes.c_void_p)
def bestfan(S, starts=3, lo=0.85):
    n = len(S); I, J, DD = [], [], []
    for i0 in range(0, n, 500):
        d = d2(S[i0:i0 + 500], S); a, b = np.nonzero(d >= lo * lo); m = (i0 + a) < b; I.append((i0 + a[m]).astype(np.int32)); J.append(b[m].astype(np.int32)); DD.append(np.sqrt(d[a[m], b[m]]))
    I, J, DD = np.concatenate(I), np.concatenate(J), np.concatenate(DD); o = np.argsort(-DD); I, J, DD = np.ascontiguousarray(I[o]), np.ascontiguousarray(J[o]), DD[o]
    S = np.ascontiguousarray(S); alive = np.ones(n, np.uint8); lab = np.zeros(n, np.uint8)
    def phi(z):
        E = np.ascontiguousarray(SIMP @ rot(z[:6]).T, dtype=np.float64); c = np.ascontiguousarray(z[6:], dtype=np.float64)
        k = lib_c.worst(ctypes.c_int(n), P_(S), P_(E), P_(c), P_(alive), ctypes.c_long(len(I)), P_(I), P_(J), P_(lab))
        return float(DD[k]) if k >= 0 else lo
    best = (9, None)
    for rs_ in range(starts):
        z = np.r_[rng.uniform(-np.pi, np.pi, 6), np.zeros(4)]; f = phi(z); sig = np.r_[np.full(6, 0.3), np.full(4, 0.03)]
        for it in range(300):
            Z = z[None] + sig[None] * rng.normal(size=(8, 10)); fs = [phi(q) for q in Z]; o = int(np.argmin(fs))
            if fs[o] < f: z, f = Z[o], fs[o]
            else: sig *= 0.95
            if sig[0] < 1e-3: break
        if f < best[0]: best = (f, z)
    return best
base = [(p, 1.0) for p in P]
for r in rs:
    S = sample(base + [(q, 1.0 + r) for q in Q], 3000); f, z = bestfan(S)
    print(json.dumps({'r': r, 'best_fan': round(f, 4)}), flush=True)
