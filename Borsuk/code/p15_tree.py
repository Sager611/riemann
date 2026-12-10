# P15 configuration tree (sampled simulation) for one u: feasible (P4,P5) configs (d0 = 4, ABPR chain) by rejection +
# random walk; node = subset of configs; body = H(u) ∩ B(c4, 1 + r4) ∩ B(c5, 1 + r5) (enclosing balls of the node's P4, P5);
# leaf if the best sampled fan < 1 - margin; else split along the principal axis of the node's configs.
import os as _paths_os
import numpy as np, sys, json, time, ctypes
sys.path.insert(0, 'Borsuk/code')
from p5_T import H_params
from p6_survey import d2
from p6_cones import rot, SIMP
u = json.loads(sys.argv[1]); ncfg, margin, budget, seed = int(sys.argv[2]), float(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5]); d0 = int(sys.argv[6]) if len(sys.argv) > 6 else 4
rng = np.random.default_rng(seed); rho, P = H_params(u); R = np.sqrt(rho)
def aff_dist(pt, pts):
    A = (pts[1:] - pts[0]).T; x, *_ = np.linalg.lstsq(A, pt - pts[0], rcond=None); return float(np.linalg.norm(A @ x + pts[0] - pt)), A @ x + pts[0]
def ok5(Q):
    if np.any(d2(Q, Q) > 1 + 1e-12) or np.any(Q[:, 3] > 0.5): return False
    M = np.vstack([Q.T, np.ones(5)])
    try: th = np.linalg.solve(M, np.r_[0, 0, 0, 0, 1.0])
    except np.linalg.LinAlgError: return False
    if np.any(th <= 0): return False
    hs = [aff_dist(np.zeros(4), np.delete(Q, j, 0))[0] for j in range(5)]
    if hs[4] > min(hs) + 1e-12: return False
    hF, cF = aff_dist(np.zeros(4), Q[:4]); gs = [aff_dist(cF, np.delete(Q[:4], k, 0))[0] for k in range(4)]
    return gs[3] <= min(gs) + 1e-12
def ok4(Q):
    if np.any(d2(Q, Q) > 1 + 1e-12) or abs(Q[3, 3]) > 1e-9: return False
    M = np.vstack([Q[:, :3].T, np.ones(4)]); th = np.linalg.solve(M, np.r_[0, 0, 0, 1.0])
    if np.any(th <= 0): return False
    hs = [aff_dist(np.zeros(4), np.delete(Q, j, 0))[0] for j in range(4)]
    return hs[3] <= min(hs) + 1e-12
sph = lambda y: R * y / np.linalg.norm(y)
ok = ok5 if d0 == 4 else ok4; k = 2 if d0 == 4 else 1
def prop(Y, s):
    Z = Y + s * rng.normal(size=Y.shape)
    if d0 == 3: Z[:, 3] = 0
    return np.array([sph(z) for z in Z])
t0 = time.time(); cur = None
for tr in range(2_000_000):
    Y = rng.normal(size=(k, 4))
    if d0 == 3: Y[:, 3] = 0
    Y = np.array([sph(y) for y in Y])
    if ok(np.vstack([P, Y])): cur = Y; break
if cur is None: print(json.dumps({'error': 'no feasible start'})); sys.exit()
cfg = []; s = 0.05; acc = 0
for it in range(ncfg * 40):
    Y = prop(cur, s)
    if ok(np.vstack([P, Y])): cur = Y; acc += 1
    if it % 40 == 39: cfg.append(cur.copy())
    if it % 200 == 199: s *= 1.2 if acc > 60 else 0.8; acc = 0
cfg = np.array(cfg); print(json.dumps({'u': u, 'rho': round(float(rho), 4), 'd0': d0, 'configs': len(cfg), 'spread': np.round(np.ptp(cfg.reshape(len(cfg), -1), 0), 3).tolist(), 'sec': round(time.time() - t0)}), flush=True)
def sample(balls, N):
    d = rng.normal(size=(N, 4)); d /= np.linalg.norm(d, axis=1, keepdims=True); s_ = np.full(N, R)
    for c, Rb in balls:
        dc = d @ c; s_ = np.minimum(s_, dc + np.sqrt(np.maximum(dc * dc - c @ c + Rb * Rb, 0)))
    pos = d[:, 3] > 1e-12; s_[pos] = np.minimum(s_[pos], 0.5 / d[pos, 3])
    B = d * s_[:, None] * (1 - 1e-12)
    X = rng.uniform(-1, 1, (6 * N, 4)) * R; o = (X * X).sum(1) <= rho
    for c, Rb in balls: o &= ((X - c) ** 2).sum(1) <= Rb * Rb
    o &= X[:, 3] <= 0.5
    return np.concatenate([B, X[o][:N // 5]]).astype(np.float32)
lib_c = ctypes.CDLL((_paths_os.environ.get('RIEMANN_PATH_D7B91EE370', 'input-d7b91ee370.dylib'))); lib_c.worst.restype = ctypes.c_long
P_ = lambda a: a.ctypes.data_as(ctypes.c_void_p)
fanlib = []
def bestfan(S, lo=0.85):
    n = len(S); I, J, DD = [], [], []
    for i0 in range(0, n, 500):
        d = d2(S[i0:i0 + 500], S); a, b = np.nonzero(d >= lo * lo); m = (i0 + a) < b; I.append((i0 + a[m]).astype(np.int32)); J.append(b[m].astype(np.int32)); DD.append(np.sqrt(d[a[m], b[m]]))
    I, J, DD = np.concatenate(I), np.concatenate(J), np.concatenate(DD); o = np.argsort(-DD); I, J, DD = np.ascontiguousarray(I[o]), np.ascontiguousarray(J[o]), DD[o]
    S = np.ascontiguousarray(S); alive = np.ones(n, np.uint8); lab = np.zeros(n, np.uint8)
    def phi(z):
        E = np.ascontiguousarray(SIMP @ rot(z[:6]).T, dtype=np.float64); c = np.ascontiguousarray(z[6:], dtype=np.float64)
        kk = lib_c.worst(ctypes.c_int(n), P_(S), P_(E), P_(c), P_(alive), ctypes.c_long(len(I)), P_(I), P_(J), P_(lab))
        return float(DD[kk]) if kk >= 0 else lo
    best = (9, None)
    for z in fanlib:
        f = phi(z)
        if f < best[0]: best = (f, z)
        if f < 1 - margin: return best
    starts = [best[1]] if best[1] is not None else []
    starts += [np.r_[rng.uniform(-np.pi, np.pi, 6), np.zeros(4)] for _ in range(3 - len(starts))]
    for z0 in starts:
        z = z0.copy(); f = phi(z); sig = np.r_[np.full(6, 0.3), np.full(4, 0.03)]
        for it in range(300):
            Z = z[None] + sig[None] * rng.normal(size=(8, 10)); fs = [phi(q) for q in Z]; o = int(np.argmin(fs))
            if fs[o] < f: z, f = Z[o], fs[o]
            else: sig *= 0.95
            if sig[0] < 1e-3 or f < 1 - margin - 0.01: break
        if f < best[0]: best = (f, z)
        if f < 1 - margin: break
    if best[0] < 1 - margin: fanlib.append(best[1])
    return best
base = [(p, 1.0) for p in P]
stack = [(np.arange(len(cfg)), 0)]; nodes = leaves = 0; maxd = 0; t0 = time.time(); radii = []
while stack and nodes < budget:
    idx, depth = stack.pop(); nodes += 1; maxd = max(maxd, depth)
    C = cfg[idx]; balls = list(base)
    rr = []
    for j in range(k):
        c = C[:, j].mean(0); r = float(np.sqrt(((C[:, j] - c) ** 2).sum(1).max())) if len(idx) > 1 else 0.0; balls.append((c, 1.0 + r)); rr.append(r)
    f, z = bestfan(sample(balls, 3000))
    if f < 1 - margin or len(idx) <= 1:
        leaves += 1; radii.append((round(max(rr), 3), round(f, 4))); continue
    X = C.reshape(len(idx), -1); Xc = X - X.mean(0); w = np.linalg.svd(Xc, full_matrices=False)[2][0]; pr = Xc @ w; med = np.median(pr)
    stack.append((idx[pr <= med], depth + 1)); stack.append((idx[pr > med], depth + 1))
    if nodes % 10 == 0: print(json.dumps({'nodes': nodes, 'leaves': leaves, 'open': len(stack), 'maxdepth': maxd, 'last_f': round(f, 4), 'cell_r': round(max(rr), 3), 'fans': len(fanlib), 'sec': round(time.time() - t0)}), flush=True)
print(json.dumps({'done': not stack, 'nodes': nodes, 'leaves': leaves, 'maxdepth': maxd, 'fans': len(fanlib), 'leaf_r_f': radii[-20:], 'sec': round(time.time() - t0)}), flush=True)
