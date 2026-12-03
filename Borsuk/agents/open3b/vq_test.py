r"""vq_test.py - relaxed Voronoi + quarter-patch claim VQ (PATCH.md §8).  Voronoi points (|b| < BP, contacts included) keep their
Voronoi colour or move to a free colour (3, 4); patch points (|b| >= BP) keep their quarter colour (rotation a; quarters coloured by
an injective map onto {3, 4, k1, k2}) or move to the unborrowed contact colour k3 or to 3/4.  SAT for each (a, map).
Usage: vq_test.py T BP STEP files..."""
import sys, itertools; sys.path.insert(0, 'Borsuk/agents/open3b')
import numpy as np
from pysat.solvers import Cadical153
import xlib
T, BP, STEP = float(sys.argv[1]), float(sys.argv[2]), float(sys.argv[3])
def var(i, c): return int(5 * int(i) + int(c) + 1)
for f in sys.argv[4:]:
    X = xlib.load(f); n = len(X); ci = xlib.contacts(X)
    Pc, Wb, Pb = xlib.frame(X, ci); b = X @ Pb; bn = np.linalg.norm(b, axis=1); ba = np.degrees(np.arctan2(b[:, 1], b[:, 0])) % 360
    xw = X @ Wb @ Wb.T; dW = np.linalg.norm(xw[:, None, :] - Pc[None, :, :], axis=2); vor = np.argmin(dW, 1); vor[ci] = [0, 1, 2]
    nc = np.ones(n, bool); nc[ci] = False; P = nc & (bn >= BP)
    E = xlib.far_edges(X, T)
    s = Cadical153()
    for i in range(n): s.add_clause([var(i, c) for c in range(5)])
    for i, j in E:
        for c in range(5): s.add_clause([-var(i, c), -var(j, c)])
    for k in range(3): s.add_clause([var(ci[k], k)])
    for i in np.flatnonzero(~P & nc):
        for c in range(3):
            if c != vor[i]: s.add_clause([-var(i, c)])
    maps = []
    for k1, k2 in itertools.permutations(range(3), 2):
        for perm in set(itertools.permutations([3, 4, k1, k2])): maps.append(perm)
    good = 0; tot = 0
    for a in np.arange(0, 90, STEP):
        q = ((((ba - a) % 360) // 90).astype(int)) % 4
        for mp in maps:
            k3 = [k for k in range(3) if k not in mp][0]
            ass = []
            for i in np.flatnonzero(P):
                allowed = {mp[q[i]], k3, 3, 4}
                ass += [-var(i, c) for c in range(5) if c not in allowed]
            tot += 1; good += s.solve(assumptions=ass)
    s.delete()
    print(f'{f.split("/")[-1]:40s} n {n:5d} T {T} BP {BP}: patch {int(P.sum())} (|b| max {bn.max():.3f}); VQ valid {good}/{tot}', flush=True)
