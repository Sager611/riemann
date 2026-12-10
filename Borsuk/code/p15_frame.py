# Best sampled fan (and optional beta5 bracket) of an outer body ∩ ⋂ B(w, 1) for given witness points w (not renormalised).
import os as _paths_os
import numpy as np, sys, json, time, ctypes
sys.path.insert(0, 'Borsuk/code')
from p6_pd import body
from p6_survey import d2, cegar
from p6_cones import rot, SIMP
specarg = sys.argv[1]; W = np.array(json.loads(sys.argv[2]), float).reshape(-1, 4); seed = int(sys.argv[3]); thrs = [float(x) for x in sys.argv[4].split(',')] if len(sys.argv) > 4 and sys.argv[4] else []
spec = json.loads(open(specarg).read()) if specarg.endswith('.json') else json.loads(specarg)
rng = np.random.default_rng(seed); rho, P, cuts = body(spec); R = np.sqrt(rho)
balls = [(p, 1.0) for p in P] + [(w, 1.0) for w in W]
def sample(N, interior=True):
    d = rng.normal(size=(N, 4)); d /= np.linalg.norm(d, axis=1, keepdims=True); s_ = np.full(N, R)
    for c, Rb in balls:
        dc = d @ c; s_ = np.minimum(s_, dc + np.sqrt(np.maximum(dc * dc - c @ c + Rb * Rb, 0)))
    for n_, c_ in cuts:
        dn = d @ n_; pos = dn > 1e-12; s_[pos] = np.minimum(s_[pos], c_ / dn[pos])
    B = d * s_[:, None] * (1 - 1e-12)
    if not interior: return B
    X = rng.uniform(-1, 1, (8 * N, 4)) * R; o = (X * X).sum(1) <= rho
    for c, Rb in balls: o &= ((X - c) ** 2).sum(1) <= Rb * Rb
    for n_, c_ in cuts: o &= X @ n_ <= c_
    return np.concatenate([B, X[o][:N // 5]]).astype(np.float32)
lib_c = ctypes.CDLL((_paths_os.environ.get('RIEMANN_PATH_D7B91EE370', 'input-d7b91ee370.dylib'))); lib_c.worst.restype = ctypes.c_long
P_ = lambda a: a.ctypes.data_as(ctypes.c_void_p)
def bestfan(S, lo=0.8, starts=4):
    n = len(S); I, J, DD = [], [], []
    for i0 in range(0, n, 500):
        d = d2(S[i0:i0 + 500], S); a, b = np.nonzero(d >= lo * lo); m = (i0 + a) < b; I.append((i0 + a[m]).astype(np.int32)); J.append(b[m].astype(np.int32)); DD.append(np.sqrt(d[a[m], b[m]]))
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
bf = bestfan(sample(3000)); out = {'witnesses': W.round(4).tolist(), 'best_fan': round(bf[0], 4), 'diam': round(bf[1], 4)}
print(json.dumps(out), flush=True)
if thrs:
    C = sample(8000, interior=False); res = {}
    for t in thrs:
        r = cegar(C, t, TL=2400, rng=rng); res[t] = r[0] + ':' + str(r[1]); print(json.dumps({'thr': t, 'res': res[t]}), flush=True)
        if r[0] == 'COL': break
