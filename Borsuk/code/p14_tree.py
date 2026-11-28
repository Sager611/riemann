# P14 tree (sampled feasibility probe): branch on support values of X.  Node = slabs lo_v <= <x, v> <= hi_v valid for X
# (from earlier branches: h_X(v) < t  =>  <x,v> < t ;  h_X(v) >= t  =>  <x,v> >= t - 1 by width <= 1).  Leaf if some
# simplex fan splits the node's sample with max piece < 1 - margin.  Else take the worst same-cone pair (x, y), v = (x-y)/|x-y|,
# t = <x, v> - eps, and branch.  Reports nodes / leaves / depth.
import numpy as np, sys, json, time
sys.path.insert(0, 'Borsuk/code')
from p6_pd import body, interior
from p6_survey import boundary, d2
from p6_cones import rot, SIMP
spec = json.loads(sys.argv[1]); M, margin, eps, budget, seed = int(sys.argv[2]), float(sys.argv[3]), float(sys.argv[4]), int(sys.argv[5]), int(sys.argv[6])
rng = np.random.default_rng(seed); rho, P, cuts = body(spec)
S0 = np.concatenate([boundary(rho, P, cuts, M, rng), interior(rho, P, cuts, M // 4, rng)]); N0 = len(S0)
D0 = np.empty((N0, N0), np.float32)
for i0 in range(0, N0, 500): D0[i0:i0 + 500] = d2(S0[i0:i0 + 500], S0)
def fanopt(idx_all, z0s):
    S = S0[idx_all]
    def obj(z):
        lab = np.argmax((S - z[6:]) @ (SIMP @ rot(z[:6]).T).T, 1); m = 0.0; arg = None
        for j in range(5):
            idx = idx_all[lab == j]
            if len(idx) < 2: continue
            sub = D0[np.ix_(idx, idx)]; v = float(sub.max())
            if v > m: m = v; a, b = np.unravel_index(int(np.argmax(sub)), sub.shape); arg = (idx[a], idx[b])
        return np.sqrt(max(m, 0)), arg
    best = (9, None, None)
    for z in z0s:
        f, arg = obj(z); sig = np.r_[np.full(6, 0.2), np.full(4, 0.02)]
        for it in range(100):
            Z = z[None] + sig[None] * rng.normal(size=(6, 10)); out = [obj(q) for q in Z]; o = int(np.argmin([q[0] for q in out]))
            if out[o][0] < f: z, (f, arg) = Z[o], out[o]
            else: sig *= 0.9
            if sig[0] < 2e-3: break
        if f < best[0]: best = (f, z, arg)
    return best
t0 = time.time(); stack = [([], None, 0)]; nodes = leaves = maxdepth = 0; fanpool = []
while stack and nodes < budget:
    slabs, z0, depth = stack.pop(); nodes += 1; maxdepth = max(maxdepth, depth)
    keep = np.ones(N0, bool)
    for v, lo, hi in slabs: h = S0 @ v; keep &= (h >= lo) & (h <= hi)
    idx_all = np.flatnonzero(keep)
    if len(idx_all) < 2: leaves += 1; continue
    starts = ([z0] if z0 is not None else []) + fanpool[-4:] + [np.r_[rng.uniform(-np.pi, np.pi, 6), np.zeros(4)]]
    f, z, arg = fanopt(idx_all, starts)
    if f < 1 - margin:
        leaves += 1; fanpool.append(z)
    else:
        x, y = S0[arg[0]], S0[arg[1]]; v = (x - y) / np.linalg.norm(x - y); t = float(x @ v) - eps
        stack.append((slabs + [(v, -9.0, t)], z, depth + 1)); stack.append((slabs + [(v, t - 1.0, 9.0)], z, depth + 1))
    if nodes % 10 == 0: print(json.dumps({'nodes': nodes, 'leaves': leaves, 'open': len(stack), 'maxdepth': maxdepth, 'last_f': round(float(f), 4), 'sec': round(time.time() - t0)}), flush=True)
print(json.dumps({'done': not stack, 'nodes': nodes, 'leaves': leaves, 'open': len(stack), 'maxdepth': maxdepth, 'sec': round(time.time() - t0)}), flush=True)
