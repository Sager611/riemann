# Crux bodies with a z-cylinder: Omega_3 ∩ {|z - c| <= r} (z = (x3, x4)): best sampled fan and beta5 bracket.
import os as _paths_os
import numpy as np, sys, json, ctypes
sys.path.insert(0, 'Borsuk/code')
from p6_pd import body
from p6_survey import d2, cegar
from p6_cones import rot, SIMP
specarg = sys.argv[1]; cz = np.array(json.loads(sys.argv[2]), float); rz = float(sys.argv[3]); seed = int(sys.argv[4]); thrs = [float(x) for x in sys.argv[5].split(',')] if len(sys.argv) > 5 and sys.argv[5] else []
spec = json.loads(open(specarg).read()) if specarg.endswith('.json') else json.loads(specarg)
rng = np.random.default_rng(seed); rho, P, cuts = body(spec); R = np.sqrt(rho)
def sample(N, interior=True):
    d = rng.normal(size=(N, 4)); d /= np.linalg.norm(d, axis=1, keepdims=True); s_ = np.full(N, R)
    for p in P:
        dp = d @ p; s_ = np.minimum(s_, dp + np.sqrt(np.maximum(dp * dp - p @ p + 1, 0)))
    for n_, c_ in cuts:
        dn = d @ n_; pos = dn > 1e-12; s_[pos] = np.minimum(s_[pos], c_ / dn[pos])
    dz = d[:, 2:]; a = (dz * dz).sum(1); b = dz @ cz; disc = b * b - a * (cz @ cz - rz * rz)
    sz = np.where(a > 1e-12, (b + np.sqrt(np.maximum(disc, 0))) / np.maximum(a, 1e-12), np.inf); s_ = np.minimum(s_, sz)
    B = d * s_[:, None] * (1 - 1e-12)
    if not interior: return B
    X = rng.uniform(-1, 1, (8 * N, 4)) * R; o = (X * X).sum(1) <= rho
    for p in P: o &= ((X - p) ** 2).sum(1) <= 1
    for n_, c_ in cuts: o &= X @ n_ <= c_
    o &= ((X[:, 2:] - cz) ** 2).sum(1) <= rz * rz
    return np.concatenate([B, X[o][:N // 5]]).astype(np.float32)
lib_c = ctypes.CDLL((_paths_os.environ.get('RIEMANN_PATH_D7B91EE370', 'input-d7b91ee370.dylib'))); lib_c.worst.restype = ctypes.c_long
P_ = lambda a: a.ctypes.data_as(ctypes.c_void_p)
def bestfan(S, lo=0.8, starts=5):
    n = len(S); I, J, DD = [], [], []
    for i0 in range(0, n, 500):
        dd = d2(S[i0:i0 + 500], S); a, b = np.nonzero(dd >= lo * lo); m = (i0 + a) < b; I.append((i0 + a[m]).astype(np.int32)); J.append(b[m].astype(np.int32)); DD.append(np.sqrt(dd[a[m], b[m]]))
    I, J, DD = np.concatenate(I), np.concatenate(J), np.concatenate(DD); o = np.argsort(-DD); I, J, DD = np.ascontiguousarray(I[o]), np.ascontiguousarray(J[o]), DD[o]
    S = np.ascontiguousarray(S); alive = np.ones(n, np.uint8); lab = np.zeros(n, np.uint8)
    def phi(z):
        E = np.ascontiguousarray(SIMP @ rot(z[:6]).T, dtype=np.float64); c = np.ascontiguousarray(z[6:], dtype=np.float64)
        kk = lib_c.worst(ctypes.c_int(n), P_(S), P_(E), P_(c), P_(alive), ctypes.c_long(len(I)), P_(I), P_(J), P_(lab))
        return float(DD[kk]) if kk >= 0 else lo
    best = 9
    for rs_ in range(starts):
        z = np.r_[rng.uniform(-np.pi, np.pi, 6), np.zeros(4)]; f = phi(z); sig = np.r_[np.full(6, 0.3), np.full(4, 0.03)]
        for it in range(300):
            Z = z[None] + sig[None] * rng.normal(size=(8, 10)); fs = [phi(q) for q in Z]; o = int(np.argmin(fs))
            if fs[o] < f: z, f = Z[o], fs[o]
            else: sig *= 0.95
            if sig[0] < 1e-3: break
        best = min(best, f)
    return best, float(DD[0])
bf = bestfan(sample(3500)); print(json.dumps({'cz': cz.tolist(), 'rz': rz, 'best_fan': round(bf[0], 4), 'diam': round(bf[1], 4)}), flush=True)
if thrs:
    C = sample(8000, interior=False)
    for t in thrs:
        r = cegar(C, t, TL=2400, rng=rng); print(json.dumps({'thr': t, 'res': r[0] + ':' + str(r[1])}), flush=True)
        if r[0] == 'COL': break
