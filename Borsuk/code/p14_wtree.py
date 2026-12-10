# Witness tree (sampled probe).  Node = convex body N = Omega ∩ halfspaces ∩ witness balls.  Splits on a cap C of N:
#   avoid: X ∩ C = ∅  -> N ∩ {<x,v> < t}         meet: X ∩ C ≠ ∅ -> X ⊂ C ⊕ B(0,1) ⊂ B(c_C, r_C + 1)
# Slab split when the worst same-cone pair (p,q) has |p-q| > 1+eps:  h_X(v) < t (p gone) | h_X(v) >= t (then <x,v> >= t-1, q gone).
# Leaf: a fan (library, then optimised) whose same-cone sample pairs are all < 1 - margin.
import os as _paths_os
import numpy as np, sys, json, time, ctypes
sys.path.insert(0, 'Borsuk/code')
from p6_pd import body, interior
from p6_survey import boundary, d2
from p6_cones import rot, SIMP
specarg, nb, margin, eps, cap, budget, seed = sys.argv[1], int(sys.argv[2]), float(sys.argv[3]), float(sys.argv[4]), float(sys.argv[5]), int(sys.argv[6]), int(sys.argv[7])
spec = json.loads(open(specarg).read()) if specarg.endswith('.json') else json.loads(specarg)
T0 = time.time(); rng = np.random.default_rng(seed); rho, P, cuts = body(spec)
S = np.concatenate([boundary(rho, P, cuts, nb, rng), interior(rho, P, cuts, nb // 4, rng)]).astype(np.float64); n = len(S)
lo2 = (0.98) ** 2; I, J, DD = [], [], []; S32 = S.astype(np.float32)
for i0 in range(0, n, 250):
    d = d2(S32[i0:i0 + 250], S32); a, b = np.nonzero(d >= lo2); s = (i0 + a) < b; I.append((i0 + a[s]).astype(np.int32)); J.append(b[s].astype(np.int32)); DD.append(np.sqrt(d[a[s], b[s]]).astype(np.float32)); del d
I, J, DD = np.concatenate(I), np.concatenate(J), np.concatenate(DD); o = np.argsort(-DD); I, J, DD = I[o], J[o], DD[o]
print(json.dumps({'samples': n, 'far_pairs': len(I), 'sec': round(time.time() - T0)}), flush=True)
lib_c = ctypes.CDLL((_paths_os.environ.get('RIEMANN_PATH_D7B91EE370', 'input-d7b91ee370.dylib'))); lib_c.worst.restype = ctypes.c_long
S32c = np.ascontiguousarray(S.astype(np.float32)); LAB = np.zeros(n, np.uint8); CUR = {}
def setnode(alive):
    m = alive[I] & alive[J]; k = np.flatnonzero(m)
    CUR['I'] = np.ascontiguousarray(I[k]); CUR['J'] = np.ascontiguousarray(J[k]); CUR['D'] = DD[k]; CUR['k'] = k; CUR['alive'] = np.ascontiguousarray(alive.astype(np.uint8))
P_ = lambda a: a.ctypes.data_as(ctypes.c_void_p)
def worst(z, alive=None):   # worst same-cone alive far pair of the current node: (dist, global pair index) or (0, -1)
    E = np.ascontiguousarray(SIMP @ rot(z[:6]).T, dtype=np.float64); c = np.ascontiguousarray(z[6:], dtype=np.float64)
    k = lib_c.worst(ctypes.c_int(n), P_(S32c), P_(E), P_(c), P_(CUR['alive']), ctypes.c_long(len(CUR['I'])), P_(CUR['I']), P_(CUR['J']), P_(LAB))
    return (float(CUR['D'][k]), int(CUR['k'][k])) if k >= 0 else (0.0, -1)
def optfan(alive, z0s, iters=150):
    best = (9.0, None)
    for z0 in z0s:
        z = z0.copy(); f = worst(z, alive)[0]; sig = np.r_[np.full(6, 0.15), np.full(4, 0.02)]
        for it in range(iters):
            Z = z[None] + sig[None] * rng.normal(size=(6, 10)); fs = [worst(q, alive)[0] for q in Z]; o = int(np.argmin(fs))
            if fs[o] < f: z, f = Z[o], fs[o]
            else: sig *= 0.9
            if sig[0] < 2e-3 or f < 1 - margin: break
        if f < best[0]: best = (f, z)
        if f < 1 - margin: break
    return best
lib = [np.r_[rng.uniform(-np.pi, np.pi, 6), np.zeros(4)] for _ in range(6)]
def alive_of(cons):
    a = np.ones(n, bool)
    for kind, x, y in cons:
        if kind == 'lt': a &= S @ x < y
        elif kind == 'ge': a &= S @ x >= y
        else: a &= ((S - x) ** 2).sum(1) <= y * y
    return a
t0 = time.time(); stack = [([], 0, 0)]; nodes = leaves = empty = maxd = maxw = 0; hist = {}
while stack and nodes < budget:
    cons, depth, nw = stack.pop(); nodes += 1; maxd = max(maxd, depth); maxw = max(maxw, nw)
    alive = alive_of(cons); setnode(alive)
    m = alive[I] & alive[J]
    if not m.any() or DD[np.flatnonzero(m)[0]] < 1 - margin: empty += 1; leaves += 1; hist[depth] = hist.get(depth, 0) + 1; continue
    # library first
    fbest = (9.0, None)
    for z in lib:
        f = worst(z, alive)[0]
        if f < fbest[0]: fbest = (f, z)
        if f < 1 - margin: break
    if fbest[0] >= 1 - margin:
        cand = sorted(lib, key=lambda z: worst(z, alive)[0])[:3]
        f, z = optfan(alive, [c.copy() for c in cand]); fbest = min(fbest, (f, z), key=lambda t: t[0])
        if f < 1 - margin: lib.append(z)
    if fbest[0] < 1 - margin: leaves += 1; hist[depth] = hist.get(depth, 0) + 1; continue
    d, k = worst(fbest[1], alive); p, q = S[I[k]], S[J[k]]
    if rng.random() < 0.5: p, q = q, p
    v = (p - q) / np.linalg.norm(p - q); hp, hq = float(p @ v), float(q @ v)
    if d > 1 + eps:
        t = hp - (d - 1) / 2; stack.append((cons + [('ge', v, t - 1)], depth + 1, nw)); stack.append((cons + [('lt', v, t)], depth + 1, nw))
    else:
        t = hp - cap; C = S[alive & (S @ v >= t)]; c = C.mean(0); r = float(np.sqrt(((C - c) ** 2).sum(1).max())) + 0.002
        stack.append((cons + [('ball', c, r + 1)], depth + 1, nw + 1)); stack.append((cons + [('lt', v, t)], depth + 1, nw))
    if nodes % 50 == 0 or nodes < 6: print(json.dumps({'nodes': nodes, 'leaves': leaves, 'empty': empty, 'open': len(stack), 'maxdepth': maxd, 'maxwit': maxw, 'lib': len(lib), 'last': round(d, 4), 'sec': round(time.time() - t0)}), flush=True)
print(json.dumps({'done': not stack, 'nodes': nodes, 'leaves': leaves, 'empty': empty, 'open': len(stack), 'maxdepth': maxd, 'maxwit': maxw, 'lib': len(lib), 'hist': hist, 'sec': round(time.time() - t0)}), flush=True)
