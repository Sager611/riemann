"""Pocket test for ssd-type sets: for a vertex x, X- = X - {x}; a virtual point b with a single active constraint
x0 in X- (<b,x0> = t, <b,y> > t for y in X- - {x0}) gives a 5-colouring of X- + {b} (edge-plane colouring of the
edge (b, x0), free rotation).  x can be added if N(x) misses colour 5 (N(x) disjoint from B5(b,x0)+{x0}) or the
Pi-directions of the remaining neighbours miss a half-open quarter.  Reports per set how many vertices x admit such b.
Usage: pocket.py TRIES FILES..."""
import sys, json, numpy as np
sys.path.insert(0, 'Borsuk/agents/sph/code')
from sphgen import nrm, sphere_pt
from edgeplane import frame, check
TR = int(sys.argv[1]); rng = np.random.default_rng(3)
def maxgap(angs):
    if len(angs) == 0: return 360.0, 0.0
    a = np.sort(np.asarray(angs) % 360); d = np.diff(np.r_[a, a[0] + 360]); k = int(np.argmax(d)); return float(d[k]), float(a[k])
for f in sys.argv[2:]:
    X = nrm(np.load(f)); keep = []
    for k in range(len(X)):
        if all(X[k] @ X[j] < 1 - 1e-9 for j in keep): keep.append(k)
    X = X[keep]; G = X @ X.T; np.fill_diagonal(G, 2); t = G.min(); n = len(X)
    A = np.abs(X @ X.T - t) < 1e-7; np.fill_diagonal(A, False)
    E = [(i, j) for i in range(n) for j in range(i + 1, n) if A[i, j]]
    h0 = np.cos(np.arccos(t) / 2); good_x = 0; how = {'c5': 0, 'quarter': 0}
    for x in range(n):
        Nx = np.flatnonzero(A[x]); Xm = [y for y in range(n) if y != x]; ok = False
        for it in range(TR):
            y0 = Xm[int(rng.integers(len(Xm)))]; b = sphere_pt(X[y0], t, rng)
            d = X[Xm] @ b; d[Xm.index(y0)] = 1
            if not np.all(d > t + 1e-9): continue
            m = nrm(X[y0] + b); B5 = set(y for y in Xm if X[y] @ m > h0 + 1e-9) | {y0}
            if not (set(Nx) & B5): ok = True; how['c5'] += 1; break
            e1, e2 = frame(X[y0], b)
            rest = [y for y in Nx if y not in B5]
            angs = [np.degrees(np.arctan2(X[y] @ e2, X[y] @ e1)) for y in rest]
            g, s = maxgap(angs)
            if g > 90 + 1e-7: ok = True; how['quarter'] += 1; break
        good_x += ok
    print(json.dumps({'f': f.split('/')[-1], 'n': n, 'theta': round(float(np.degrees(np.arccos(t))), 3), 'E': len(E), 'x_ok': good_x, 'how': how}), flush=True)
