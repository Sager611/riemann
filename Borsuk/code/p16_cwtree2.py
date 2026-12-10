# Constant-width support-interval tree (sampled probe).  X has constant width 1, so for a direction v with
# h_X(v) in [lo, hi]:  X ⊂ {lo - 1 <= <x,v> <= hi},  X meets T = N ∩ {<x,v> >= lo, x - v ∈ N} (the support point x(v)) and
# the bottom set T - v.  Witness sets enter as X ⊂ B(c, r + 1) (enclosing ball of the sampled set); empty witness set =>
# infeasible leaf.  Leaf: some fan (library / optimised) has no same-cone alive pair at distance >= 1 - margin.
# Split: critical pair (p, q) of the best fan, v = (p - q)/|p - q|, halve the feasible interval of h_X(v).
import os as _paths_os
import numpy as np, sys, json, time, ctypes
sys.path.insert(0, 'Borsuk/code')
from p6_pd import body, interior
from p6_survey import boundary, d2
from p6_cones import rot, SIMP
specarg, nb, margin, budget, seed = sys.argv[1], int(sys.argv[2]), float(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5])
init = json.loads(sys.argv[6]) if len(sys.argv) > 6 else []          # [[v, lo, hi], ...] initial support intervals
extra = np.array(json.loads(sys.argv[7]), float).reshape(-1, 4) if len(sys.argv) > 7 else np.zeros((0, 4))   # extra witness points
spec = json.loads(open(specarg).read()) if specarg.endswith('.json') else json.loads(specarg)
rng = np.random.default_rng(seed); rho, P, cuts = body(spec); R = np.sqrt(rho)
P = np.vstack([P, extra]) if len(extra) else P
S = np.concatenate([boundary(rho, P, cuts, nb, rng), interior(rho, P, cuts, nb // 4, rng)]).astype(np.float64); n = len(S)
S32 = np.ascontiguousarray(S.astype(np.float32)); lo2 = 0.975 ** 2; I, J, DD = [], [], []
for i0 in range(0, n, 250):
    d = d2(S32[i0:i0 + 250], S32); a, b = np.nonzero(d >= lo2); s = (i0 + a) < b; I.append((i0 + a[s]).astype(np.int32)); J.append(b[s].astype(np.int32)); DD.append(np.sqrt(d[a[s], b[s]]).astype(np.float32)); del d
I, J, DD = np.concatenate(I), np.concatenate(J), np.concatenate(DD); o = np.argsort(-DD); I, J, DD = I[o], J[o], DD[o]
print(json.dumps({'samples': n, 'far_pairs': len(I)}), flush=True)
lib_c = ctypes.CDLL((_paths_os.environ.get('RIEMANN_PATH_D7B91EE370', 'input-d7b91ee370.dylib'))); lib_c.worst.restype = ctypes.c_long; lib_c.count_ge.restype = ctypes.c_long
P_ = lambda a: a.ctypes.data_as(ctypes.c_void_p); LAB = np.zeros(n, np.uint8); CUR = {}
def setnode(alive):
    m = alive[I] & alive[J]; k = np.flatnonzero(m)
    CUR['I'] = np.ascontiguousarray(I[k]); CUR['J'] = np.ascontiguousarray(J[k]); CUR['D'] = DD[k]; CUR['Dc'] = np.ascontiguousarray(DD[k].astype(np.float32)); CUR['k'] = k; CUR['alive'] = np.ascontiguousarray(alive.astype(np.uint8))
def worst(z):
    E = np.ascontiguousarray(SIMP @ rot(z[:6]).T, dtype=np.float64); c = np.ascontiguousarray(z[6:], dtype=np.float64)
    k = lib_c.worst(ctypes.c_int(n), P_(S32), P_(E), P_(c), P_(CUR['alive']), ctypes.c_long(len(CUR['I'])), P_(CUR['I']), P_(CUR['J']), P_(LAB))
    return (float(CUR['D'][k]), int(CUR['k'][k])) if k >= 0 else (0.0, -1)
DDc = np.ascontiguousarray(DD.astype(np.float32))
def score(z):
    w = worst(z)[0]
    if w < 1 - margin: return w
    E = np.ascontiguousarray(SIMP @ rot(z[:6]).T, dtype=np.float64); c = np.ascontiguousarray(z[6:], dtype=np.float64)
    cnt = lib_c.count_ge(ctypes.c_int(n), P_(S32), P_(E), P_(c), P_(CUR['alive']), ctypes.c_long(len(CUR['I'])), P_(CUR['I']), P_(CUR['J']), P_(CUR['Dc']), ctypes.c_double(1 - margin), P_(LAB))
    return w + 1e-5 * cnt
def optfan(z0s, iters=250):
    best = (9.0, None)
    for z0 in z0s:
        z = z0.copy(); f = score(z); sig = np.r_[np.full(6, 0.2), np.full(4, 0.03)]
        for it in range(iters):
            Z = z[None] + sig[None] * rng.normal(size=(8, 10)); fs = [score(q) for q in Z]; o = int(np.argmin(fs))
            if fs[o] < f: z, f = Z[o], fs[o]
            else: sig *= 0.93
            if sig[0] < 1e-3 or f < 1 - margin: break
        f = worst(z)[0]
        if f < best[0]: best = (f, z)
        if f < 1 - margin: break
    return best
lib = [np.r_[rng.uniform(-np.pi, np.pi, 6), np.zeros(4)] for _ in range(6)]
def in_body(X, halves, balls):   # membership of arbitrary points in the node body (root body + node constraints)
    ok = (X * X).sum(1) <= rho * (1 + 1e-9)
    for p in P: ok &= ((X - p) ** 2).sum(1) <= 1 + 1e-9
    for nn, c in cuts: ok &= X @ nn <= c + 1e-9
    for v, lo_, hi_ in halves: t = X @ v; ok &= (t >= lo_ - 1e-12) & (t <= hi_ + 1e-12)
    for c, r in balls: ok &= ((X - c) ** 2).sum(1) <= r * r
    return ok
def make_node(ivals):   # ivals: list of (v, lo, hi): returns (alive, balls) or None if infeasible
    halves = [(v, lo_ - 1, hi_) for v, lo_, hi_ in ivals]; balls = []
    for rounds in range(2):   # witness balls depend on the body; two passes
        alive = in_body(S, halves, balls); nb_ = []
        for v, lo_, hi_ in ivals:
            t = S @ v; top = alive & (t >= lo_) & (t <= hi_)
            idx = np.flatnonzero(top)
            if len(idx): idx = idx[in_body(S[idx] - v, halves, balls)]
            if len(idx) == 0: return None
            T = S[idx]; c = T.mean(0); r = float(np.sqrt(((T - c) ** 2).sum(1).max())) + 0.01
            nb_.append((c, r + 1)); B_ = T - v; c2 = B_.mean(0); nb_.append((c2, r + 1))
        balls = nb_
    alive = in_body(S, halves, balls)
    return alive, balls
margin_limited = [0]; t0 = time.time(); root_iv = [(np.array(v, float) / np.linalg.norm(v), lo_, hi_) for v, lo_, hi_ in init]
stack = [(root_iv, 0)]; nodes = leaves = infeas = maxd = 0; hist = {}
while stack and nodes < budget:
    ivals, depth = stack.pop(); nodes += 1; maxd = max(maxd, depth)
    mk = make_node(ivals)
    if mk is None: infeas += 1; leaves += 1; continue
    alive, balls = mk; setnode(alive)
    if len(CUR['I']) == 0 or CUR['D'][0] < 1 - margin: leaves += 1; infeas += 1; continue
    fbest = (9.0, None)
    for z in lib:
        f = worst(z)[0]
        if f < fbest[0]: fbest = (f, z)
        if f < 1 - margin: break
    if fbest[0] >= 1 - margin:
        cand = sorted(lib, key=lambda z: score(z))[:3] + [np.r_[rng.uniform(-np.pi, np.pi, 6), np.zeros(4)] for _ in range(2)]; f, z = optfan([c.copy() for c in cand])
        if f < fbest[0]: fbest = (f, z)
        if f < 1 - margin: lib.append(z)
    if fbest[0] < 1 - margin: leaves += 1; hist[depth] = hist.get(depth, 0) + 1; continue
    d, k = worst(fbest[1]); p, q = S[I[k]], S[J[k]]; v = (p - q) / np.linalg.norm(p - q)
    if d <= 1.0 + 1e-3:   # margin-limited: use the width-maximising direction among the top same-cone pairs of the best fan
        E = SIMP @ rot(fbest[1][:6]).T; lab_ = np.argmax((S - fbest[1][6:]) @ E.T, 1); sel = np.flatnonzero((lab_[CUR['I']] == lab_[CUR['J']]))[:200]
        best_w = -1
        for kk in sel:
            a_, b_ = S[CUR['I'][kk]], S[CUR['J'][kk]]; vv = (a_ - b_) / np.linalg.norm(a_ - b_); tv_ = S[alive] @ vv; wex = float(tv_.max() - tv_.min())
            if wex > best_w: best_w, v, d = wex, vv, float(np.linalg.norm(a_ - b_))
        margin_limited[0] += 1
    al = S[alive]; tv = al @ v; hN, hNm = float(tv.max()), float(-tv.min()); lo_, hi_ = max(1 - hNm, 1 - R), min(hN, R)
    # existing interval for (almost) the same direction?
    for (w, a_, b_) in ivals:
        if w @ v > 0.999: lo_, hi_ = max(lo_, a_), min(hi_, b_)
        if w @ v < -0.999: lo_, hi_ = max(lo_, 1 - b_), min(hi_, 1 - a_)
    if hi_ <= lo_: infeas += 1; leaves += 1; continue
    mid = (lo_ + hi_) / 2
    stack.append((ivals + [(v, mid, hi_)], depth + 1)); stack.append((ivals + [(v, lo_, mid)], depth + 1))
    if nodes % 25 == 0: print(json.dumps({'nodes': nodes, 'leaves': leaves, 'infeasible': infeas, 'open': len(stack), 'maxdepth': maxd, 'lib': len(lib), 'last': round(d, 4), 'width_excess': round(hN + hNm - 1, 4), 'mlim': margin_limited[0], 'sec': round(time.time() - t0)}), flush=True)
print(json.dumps({'done': not stack, 'nodes': nodes, 'leaves': leaves, 'infeasible': infeas, 'open': len(stack), 'maxdepth': maxd, 'lib': len(lib), 'hist': hist, 'sec': round(time.time() - t0)}), flush=True)
