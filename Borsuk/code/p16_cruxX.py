# Crux sets: greedy near-complete diameter-1 subsets X of an outer body (default Omega_3) containing the contact triangle;
# candidates are boundary/interior samples; a candidate is added if within distance 1 of all points of X (random order,
# far-first bias).  Report the best sampled fan of X (max same-cone distance among points of X).
import os as _paths_os
import numpy as np, sys, json, time, ctypes
sys.path.insert(0, 'Borsuk/code')
from p6_pd import body, interior
from p6_survey import boundary, d2
from p6_cones import rot, SIMP
specarg, nsets, ncand, seed = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4])
spec = json.loads(open(specarg).read()) if specarg.endswith('.json') else json.loads(specarg)
rng = np.random.default_rng(seed); rho, P, cuts = body(spec)
lib_c = ctypes.CDLL((_paths_os.environ.get('RIEMANN_PATH_D7B91EE370', 'input-d7b91ee370.dylib'))); lib_c.worst.restype = ctypes.c_long
P_ = lambda a: a.ctypes.data_as(ctypes.c_void_p)
def bestfan(S, lo=0.7, starts=4):
    S = S.astype(np.float32); n = len(S); I, J, DD = [], [], []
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
    return best, float(DD[0]) if len(DD) else 0
vals = []
for s in range(nsets):
    C = np.concatenate([boundary(rho, P, cuts, ncand, rng), interior(rho, P, cuts, ncand // 4, rng)])
    C = C[rng.permutation(len(C))]
    # far-first bias: a random direction field; sort by a random linear functional's absolute value mixed with radius
    w = rng.normal(size=4); w /= np.linalg.norm(w); key = np.linalg.norm(C, axis=1) + 0.3 * rng.random(len(C)); C = C[np.argsort(-key)]
    X = list(P); Xa = np.array(X)
    for c in C:
        if np.all(((Xa - c) ** 2).sum(1) <= 1.0):
            X.append(c); Xa = np.array(X)
    Xa = np.array(X); f, dm = bestfan(Xa)
    r = np.linalg.norm(Xa, axis=1); vals.append(f)
    print(json.dumps({'set': s, 'points': len(Xa), 'diam': round(dm, 4), 'near_contact(|x|>R-0.02)': int((r > np.sqrt(rho) - 0.02).sum()), 'best_fan': round(f, 4)}), flush=True)
if vals: print(json.dumps({'worst_best_fan': round(max(vals), 4), 'mean': round(float(np.mean(vals)), 4)}))
