r"""ve_test.py - Voronoi-slab extension claim VE(T, betaA) (open3b, PATCH.md §8): fix the colour of every point with |b| < betaA
(contacts included) to the index of its nearest contact in W (Voronoi of the W-projection); leave all other points free; SAT for a
5-colouring of G_T(X).  Also reports whether the fixed part alone is proper (internal margin).  Usage: ve_test.py T betaA files..."""
import sys; sys.path.insert(0, 'Borsuk/agents/open3b')
import numpy as np
from pysat.solvers import Cadical153
import xlib
T, BA = float(sys.argv[1]), float(sys.argv[2])
def var(i, c): return int(5 * int(i) + int(c) + 1)
for f in sys.argv[3:]:
    X = xlib.load(f); n = len(X); ci = xlib.contacts(X)
    if ci is None: print(f'{f}: no contacts'); continue
    Pc, Wb, Pb = xlib.frame(X, ci); b = X @ Pb; bn = np.linalg.norm(b, axis=1)
    xw = X @ Wb @ Wb.T; dW = np.linalg.norm(xw[:, None, :] - Pc[None, :, :], axis=2); vor = np.argmin(dW, 1); vor[ci] = [0, 1, 2]
    fixed = bn < BA; fixed[ci] = True
    E = xlib.far_edges(X, T)
    internal_bad = int(np.count_nonzero(fixed[E[:, 0]] & fixed[E[:, 1]] & (vor[E[:, 0]] == vor[E[:, 1]])))
    s = Cadical153()
    for i in range(n): s.add_clause([var(i, c) for c in range(5)])
    for i, j in E:
        for c in range(5): s.add_clause([-var(i, c), -var(j, c)])
    ok_free = s.solve()
    ok_ve = s.solve(assumptions=[var(i, vor[i]) for i in np.flatnonzero(fixed)]) if internal_bad == 0 else False
    s.delete()
    print(f'{f.split("/")[-1]:40s} n {n:5d} T {T} betaA {BA}: fixed {int(fixed.sum())}, free {n - int(fixed.sum())}; internal monochromatic T-pairs {internal_bad}; '
          f'5-colourable {ok_free}; Voronoi slab extends {ok_ve}', flush=True)
