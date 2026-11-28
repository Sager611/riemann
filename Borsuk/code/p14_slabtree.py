# CSP-guided slab tree (sampled probe) with a fixed fan family: node = slabs (support-value case splits, both branches
# convex); leaf = some fan has no same-cone sample pair at distance >= 1 - margin inside the node body.  Split choice: for
# the fan with the fewest zone pairs, take its zone point p and the farthest zone point q of any other fan (|p - q| > 1);
# v = (p - q)/|p - q|, t = <p, v> - eps: branch A: <x,v> < t (kills p), branch B: <x,v> >= t - 1 (kills q if |p-q| > 1+eps).
import numpy as np, sys, json, time
sys.path.insert(0, 'Borsuk/code')
from p6_pd import body, interior
from p6_survey import boundary, d2
from p6_cones import rot, SIMP
u = json.loads(sys.argv[1]); fanfile = sys.argv[2]; nb, margin, eps, budget = int(sys.argv[3]), float(sys.argv[4]), float(sys.argv[5]), int(sys.argv[6])
rng = np.random.default_rng(7); rho, P, cuts = body({'u': u})
S = np.concatenate([boundary(rho, P, cuts, nb, rng), interior(rho, P, cuts, nb // 5, rng)]); n = len(S)
D = np.empty((n, n), np.float32)
for i0 in range(0, n, 500): D[i0:i0 + 500] = d2(S[i0:i0 + 500], S)
fans = np.load(fanfile); L = [np.argmax((S - z[6:]) @ (SIMP @ rot(z[:6]).T).T, 1) for z in fans]
thr2 = (1 - margin) ** 2
def zone(keep, k):
    out = []
    for j in range(5):
        idx = np.flatnonzero(keep & (L[k] == j)); sub = D[np.ix_(idx, idx)]; a, b = np.nonzero(np.triu(sub >= thr2, 1)); out.append(np.c_[idx[a], idx[b]])
    return np.concatenate(out)
t0 = time.time(); stack = [(np.ones(n, bool), 0)]; nodes = leaves = maxdepth = 0
while stack and nodes < budget:
    keep, depth = stack.pop(); nodes += 1; maxdepth = max(maxdepth, depth)
    Z = [zone(keep, k) for k in range(len(fans))]; sizes = [len(z) for z in Z]
    if min(sizes) == 0: leaves += 1; continue
    k0 = int(np.argmin(sizes)); pts0 = np.unique(Z[k0].ravel())
    others = np.unique(np.concatenate([Z[k].ravel() for k in range(len(fans)) if k != k0]))
    sub = D[np.ix_(pts0, others)]; a, b = np.unravel_index(int(np.argmax(sub)), sub.shape)
    p, q = S[pts0[a]], S[others[b]]; dist = float(np.sqrt(sub[a, b]))
    if dist <= 1 + eps:   # no separating incompatibility: split on the zone pair of fan k0 itself
        pa, pb = Z[k0][0]; p, q = S[pa], S[pb]; dist = float(np.linalg.norm(p - q))
    v = (p - q) / np.linalg.norm(p - q); t = float(p @ v) - eps; h = S @ v
    stack.append((keep & (h < t), depth + 1)); stack.append((keep & (h >= t - 1), depth + 1))
    if nodes % 25 == 0: print(json.dumps({'nodes': nodes, 'leaves': leaves, 'open': len(stack), 'maxdepth': maxdepth, 'min_zone': min(sizes), 'split_dist': round(dist, 4), 'sec': round(time.time() - t0)}), flush=True)
print(json.dumps({'done': not stack, 'nodes': nodes, 'leaves': leaves, 'open': len(stack), 'maxdepth': maxdepth, 'sec': round(time.time() - t0)}), flush=True)
