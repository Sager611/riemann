# Generalised sampled tree for one u: node = (subset of feasible contact configurations, support intervals).
# Body = H(u) ∩ B(c4, 1 + r4) [∩ B(c5, 1 + r5)] (enclosing balls of the node's configurations) ∩ support slabs, with the
# constant-width support witnesses of p16_cwtree.  Splits: configuration split (principal axis) when the witness radius
# exceeds RW, else a support-interval split along the critical pair of the best fan.  Leaf: best sampled fan < 1 - margin.
import os as _paths_os
import numpy as np, sys, json, time, ctypes, subprocess
sys.path.insert(0, 'Borsuk/code')
from p5_T import H_params
from p6_survey import d2
from p6_cones import rot, SIMP
u = json.loads(sys.argv[1]); d0 = int(sys.argv[2]); ncfg, margin, budget, seed, RW = int(sys.argv[3]), float(sys.argv[4]), int(sys.argv[5]), int(sys.argv[6]), float(sys.argv[7])
rng = np.random.default_rng(seed); rho, P = H_params(u); R = np.sqrt(rho)
# configurations: penalty sampler (p16_config2) seeds + random walk with the exact checks
exec(open('Borsuk/code/p16_config2.py').read().split('best = None')[0].replace("u = json.loads(sys.argv[1]); d0 = int(sys.argv[2]); seed = int(sys.argv[3]); rng = np.random.default_rng(seed)", "").replace("rho, P = H_params(u); R = np.sqrt(rho); k = 2 if d0 == 4 else 1", "k = 2 if d0 == 4 else 1"))
cfg = []; tries = 0
while len(cfg) < 4 and tries < 200:
    tries += 1; y0 = rng.normal(size=k * 4); y0[2::4] -= 1.5
    from scipy.optimize import minimize
    r = minimize(pen, y0, method='L-BFGS-B', options={'maxiter': 400})
    if r.fun < 1e-12: cfg.append(r.x)
if not cfg: print(json.dumps({'u': u, 'd0': d0, 'result': 'no configuration'})); sys.exit()
walk = []; cur = cfg[0]; s = 0.03; it = 0
while len(walk) < ncfg and it < ncfg * 60:
    it += 1; z = cur + s * rng.normal(size=cur.shape)
    if pen(z, sl=0) == 0: cur = z
    if it % 20 == 0: walk.append(pts_of(cur).ravel())
    if it % 2000 == 0 and len(cfg) > 1: cur = cfg[(it // 2000) % len(cfg)]
CF = np.array(walk); print(json.dumps({'u': u, 'd0': d0, 'rho': round(float(rho), 4), 'configs': len(CF), 'spread': np.round(np.ptp(CF, 0), 3).tolist()}), flush=True)
cut = [(np.array([0, 0, 0, 1.0]), 0.5)]
def sample(balls, halves, wballs, N):
    d = rng.normal(size=(N, 4)); d /= np.linalg.norm(d, axis=1, keepdims=True); s_ = np.full(N, R)
    for c, Rb in balls + wballs:
        dc = d @ c; s_ = np.minimum(s_, dc + np.sqrt(np.maximum(dc * dc - c @ c + Rb * Rb, 0)))
    pos = d[:, 3] > 1e-12; s_[pos] = np.minimum(s_[pos], 0.5 / d[pos, 3])
    for v, lo_, hi_ in halves:   # lo_ <= <x,v> <= hi_ (rays from 0 assume 0 inside)
        dv = d @ v; p_ = dv > 1e-12; s_[p_] = np.minimum(s_[p_], hi_ / dv[p_]); n_ = dv < -1e-12; s_[n_] = np.minimum(s_[n_], lo_ / dv[n_])
    B = d * s_[:, None] * (1 - 1e-12)
    X = rng.uniform(-1, 1, (8 * N, 4)) * R; o = (X * X).sum(1) <= rho
    for c, Rb in balls + wballs: o &= ((X - c) ** 2).sum(1) <= Rb * Rb
    o &= X[:, 3] <= 0.5
    for v, lo_, hi_ in halves: t = X @ v; o &= (t >= lo_) & (t <= hi_)
    return np.concatenate([B, X[o][:N // 5]]).astype(np.float32)
lib_c = ctypes.CDLL((_paths_os.environ.get('RIEMANN_PATH_D7B91EE370', 'input-d7b91ee370.dylib'))); lib_c.worst.restype = ctypes.c_long
P_ = lambda a: a.ctypes.data_as(ctypes.c_void_p); fanlib = [np.r_[rng.uniform(-np.pi, np.pi, 6), np.zeros(4)] for _ in range(4)]
def bestfan(S, lo=0.85):
    S = np.ascontiguousarray(S); n = len(S); I, J, DD = [], [], []
    for i0 in range(0, n, 500):
        dd = d2(S[i0:i0 + 500], S); a, b = np.nonzero(dd >= lo * lo); m = (i0 + a) < b; I.append((i0 + a[m]).astype(np.int32)); J.append(b[m].astype(np.int32)); DD.append(np.sqrt(dd[a[m], b[m]]))
    I, J, DD = np.concatenate(I), np.concatenate(J), np.concatenate(DD); o = np.argsort(-DD); I, J, DD = np.ascontiguousarray(I[o]), np.ascontiguousarray(J[o]), DD[o]
    alive = np.ones(n, np.uint8); lab = np.zeros(n, np.uint8)
    def phi(z):
        E = np.ascontiguousarray(SIMP @ rot(z[:6]).T, dtype=np.float64); c = np.ascontiguousarray(z[6:], dtype=np.float64)
        kk = lib_c.worst(ctypes.c_int(n), P_(S), P_(E), P_(c), P_(alive), ctypes.c_long(len(I)), P_(I), P_(J), P_(lab))
        return (float(DD[kk]), int(kk)) if kk >= 0 else (lo, -1)
    best = (9, None, -1)
    for z in fanlib:
        f, kk = phi(z)
        if f < best[0]: best = (f, z, kk)
        if f < 1 - margin: return best, S, I, J
    for z0 in [best[1]] + [np.r_[rng.uniform(-np.pi, np.pi, 6), np.zeros(4)] for _ in range(2)]:
        z = z0.copy(); f, kk = phi(z); sig = np.r_[np.full(6, 0.25), np.full(4, 0.03)]
        for it in range(250):
            Z = z[None] + sig[None] * rng.normal(size=(8, 10)); fs = [phi(q)[0] for q in Z]; o_ = int(np.argmin(fs))
            if fs[o_] < f: z, f = Z[o_], fs[o_]
            else: sig *= 0.94
            if sig[0] < 1e-3 or f < 1 - margin - 0.005: break
        f, kk = phi(z)
        if f < best[0]: best = (f, z, kk)
        if f < 1 - margin: fanlib.append(z); break
    return best, S, I, J
base = [(p, 1.0) for p in P]
stack = [(np.arange(len(CF)), [(np.array([0, 0, 0, 1.0]), 1 - R, 0.5)], 0)]; nodes = leaves = infeas = 0; maxd = 0; t0 = time.time(); csplits = ssplits = 0
while stack and nodes < budget:
    idx, ivals, depth = stack.pop(); nodes += 1; maxd = max(maxd, depth)
    C = CF[idx].reshape(len(idx), k, 4); wb = []; rmax = 0
    for j in range(k):
        c = C[:, j].mean(0); r = float(np.sqrt(((C[:, j] - c) ** 2).sum(1).max())) if len(idx) > 1 else 0.0; wb.append((c, 1.0 + r + 0.002)); rmax = max(rmax, r)
    halves = [(v, lo_ - 1, hi_) for v, lo_, hi_ in ivals]
    S = sample(base, halves, wb, 3500)
    # support witnesses (enclosing balls of the sampled support sets)
    sw = []; bad = False
    for v, lo_, hi_ in ivals:
        tv = S @ v; T = S[(tv >= lo_) & (tv <= hi_)]
        if len(T) == 0: bad = True; break
        c = T.mean(0); r = float(np.sqrt(((T - c) ** 2).sum(1).max())) + 0.01; sw.append((c, 1 + r)); sw.append((c - v, 1 + r))
    if bad: infeas += 1; leaves += 1; continue
    if sw: S = sample(base, halves, wb + sw, 3500)
    if len(S) < 50: infeas += 1; leaves += 1; continue
    (f, z, kk), Ss, I, J = bestfan(S)
    if f < 1 - margin: leaves += 1; continue
    if rmax > RW and len(idx) > 1:   # configuration split
        X = CF[idx]; Xc = X - X.mean(0); w = np.linalg.svd(Xc, full_matrices=False)[2][0]; pr = Xc @ w; med = np.median(pr)
        stack.append((idx[pr <= med], ivals, depth + 1)); stack.append((idx[pr > med], ivals, depth + 1)); csplits += 1
    else:
        p, q = Ss[I[kk]].astype(float), Ss[J[kk]].astype(float); v = (p - q) / np.linalg.norm(p - q); tv = Ss @ v
        hN, hNm = float(tv.max()), float(-tv.min()); lo_, hi_ = max(1 - hNm, 1 - R), min(hN, R)
        for (w_, a_, b_) in ivals:
            if w_ @ v > 0.999: lo_, hi_ = max(lo_, a_), min(hi_, b_)
            if w_ @ v < -0.999: lo_, hi_ = max(lo_, 1 - b_), min(hi_, 1 - a_)
        if hi_ <= lo_: infeas += 1; leaves += 1; continue
        mid = (lo_ + hi_) / 2; stack.append((idx, ivals + [(v, mid, hi_)], depth + 1)); stack.append((idx, ivals + [(v, lo_, mid)], depth + 1)); ssplits += 1
    if nodes % 25 == 0: print(json.dumps({'nodes': nodes, 'leaves': leaves, 'infeasible': infeas, 'open': len(stack), 'maxdepth': maxd, 'csplits': csplits, 'ssplits': ssplits, 'last': round(f, 4), 'wr': round(rmax, 3), 'sec': round(time.time() - t0)}), flush=True)
print(json.dumps({'done': not stack, 'nodes': nodes, 'leaves': leaves, 'infeasible': infeas, 'open': len(stack), 'maxdepth': maxd, 'csplits': csplits, 'ssplits': ssplits, 'sec': round(time.time() - t0)}), flush=True)
