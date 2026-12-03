r"""ks_geom.py - is a 'KS-any' failure witness realisable at r = 1/3, T = 0.999, beta = 1/4?  A proper partial colouring where a patch
point x (cell 0) is stuck (neighbours y0 (colour 0, cell 0), y3 (3), y4 (4); x's other contact colours deleted by exterior points d1,
d2 of cells 1, 2) and all three basic swaps are blocked by alternating paths of depth 3:
  (0,3): y0 – w1(3) – v1(0, cell 0) – y3;  (0,4): y0 – w2(4) – v2(0, cell 0) – y4;  (3,4): y3 – a(4) – b(3) – y4.
Edges listed are >= T; same-colour pairs must be < T (properness); all pairs <= 1; patch points |b| > 1/4.  SLSQP max slack.
Usage: ks_geom.py NSTART SEED"""
import sys, itertools; sys.path.insert(0, 'Borsuk/agents/open3b')
import numpy as np
from scipy.optimize import minimize
import c3b
NST, SEED = int(sys.argv[1]), int(sys.argv[2]); rng = np.random.default_rng(SEED)
R = 1 / np.sqrt(3); P = c3b.P[:3]; T2 = 0.998001; B2 = 1 / 16
names = ['x', 'y0', 'y3', 'y4', 'w1', 'v1', 'w2', 'v2', 'a', 'b', 'd1', 'd2']
colr = {'x': None, 'y0': 0, 'y3': 3, 'y4': 4, 'w1': 3, 'v1': 0, 'w2': 4, 'v2': 0, 'a': 4, 'b': 3, 'd1': 1, 'd2': 2}
cell = {'x': 0, 'y0': 0, 'v1': 0, 'v2': 0, 'd1': 1, 'd2': 2}
edges = [('x', 'y0'), ('x', 'y3'), ('x', 'y4'), ('x', 'd1'), ('x', 'd2'), ('y0', 'w1'), ('w1', 'v1'), ('v1', 'y3'), ('y0', 'w2'), ('w2', 'v2'),
         ('v2', 'y4'), ('y3', 'a'), ('a', 'b'), ('b', 'y4')]
I = {nm: i for i, nm in enumerate(names)}
same = [(p, q) for p, q in itertools.combinations(names, 2) if colr[p] is not None and colr[p] == colr[q]]
def cons(v):
    X = v[:-1].reshape(len(names), 4); t = v[-1]; out = []
    for nm in names:
        p = X[I[nm]]; out += [R * R - p @ p - t] + list(1 - ((p[None] - P) ** 2).sum(1) - t)
        if nm in cell:
            d = ((p[:2][None] - P[:, :2]) ** 2).sum(1); c = cell[nm]; out += [d[j] - d[c] - t for j in range(3) if j != c]
        bb = p[2:] @ p[2:]
        out.append((B2 - bb - t) if nm in ('d1', 'd2') else (bb - B2 - t))
    for i in range(len(names)):
        for j in range(i + 1, len(names)): out.append(1 - ((X[i] - X[j]) ** 2).sum() - t)
    for p, q in edges: out.append(((X[I[p]] - X[I[q]]) ** 2).sum() - T2 - t)
    for p, q in same: out.append(T2 - ((X[I[p]] - X[I[q]]) ** 2).sum() - t)
    # the exterior deleters must not be T-far from patch points of their own colour (frozen colouring proper vs patch colours)
    for dn, c in (('d1', 1), ('d2', 2)):
        for nm in names:
            if colr[nm] == c and nm != dn: out.append(T2 - ((X[I[dn]] - X[I[nm]]) ** 2).sum() - t)
    return np.array(out)
best = (-9, None)
for s in range(NST):
    X0 = []
    for nm in names:
        a_ = rng.uniform(0, 2 * np.pi); rb = rng.uniform(0.05, 0.24) if nm in ('d1', 'd2') else rng.uniform(0.3, 0.55)
        c = cell.get(nm, int(rng.integers(3)))
        X0.append(np.r_[P[c][:2] * rng.uniform(0.05, 0.6), rb * np.cos(a_), rb * np.sin(a_)])
    v0 = np.r_[np.concatenate(X0), -0.2]
    r = minimize(lambda v: -v[-1], v0, constraints=[{'type': 'ineq', 'fun': cons}], method='SLSQP', options={'maxiter': 2000, 'ftol': 1e-12})
    c = cons(r.x).min()
    val = r.x[-1] if c > -1e-8 else -9
    if val > best[0]: best = (val, r.x)
    print(f'start {s}: slack {val:.5f}', flush=True)
print(f'BEST slack {best[0]:.5f}: ' + ('KS-any witness REALISABLE' if best[0] > 0 else 'not realised'), flush=True)
if best[0] > 0: np.save('Borsuk/agents/open3b/out/ks_witness.npy', np.vstack([P, best[1][:-1].reshape(len(names), 4)]))
