r"""v2_test.py - Claim V2 (PATCH.md §9): G_T(X) has a proper colouring with c(x) in {Voronoi part of x, 3, 4} (contacts: own index or
3, 4).  Equivalently: the bad pairs (same part, distance >= T) have a vertex cover C with G_T[C] bipartite.  SAT.  Also reports the
size of the smallest such C found greedily (points recoloured) and |b| range of recoloured points.  Usage: v2_test.py T files..."""
import sys; sys.path.insert(0, 'Borsuk/agents/open3b')
import numpy as np
from pysat.solvers import Cadical153
from pysat.card import CardEnc
import xlib
T = float(sys.argv[1]); import os; BFIX = float(os.environ.get('BFIX', '-1'))   # points with |b| <= BFIX must keep Voronoi
for f in sys.argv[2:]:
    X = xlib.load(f); n = len(X); ci = xlib.contacts(X)
    if ci is None: ci = xlib.contacts_row(X)
    if ci is None: print(f, 'no contacts'); continue
    Pc, Wb, Pb = xlib.frame(X, ci); b = X @ Pb; bn = np.linalg.norm(b, axis=1)
    xw = X @ Wb @ Wb.T; dW = np.linalg.norm(xw[:, None, :] - Pc[None, :, :], axis=2); vor = np.argmin(dW, 1); vor[ci] = [0, 1, 2]
    E = np.asarray(xlib.far_edges(X, T))
    bad = E[vor[E[:, 0]] == vor[E[:, 1]]] if len(E) else np.zeros((0, 2), int)
    # vars: c_x = 1 + x (recoloured), z_x = 1 + n + x (colour 4 if recoloured else 3)
    s = Cadical153(); c = lambda x: int(x) + 1; z = lambda x: int(x) + 1 + n
    for x, y in bad: s.add_clause([c(x), c(y)])
    for x in np.flatnonzero(bn <= BFIX): s.add_clause([-c(x)])
    for x, y in E:
        s.add_clause([-c(x), -c(y), z(x), z(y)]); s.add_clause([-c(x), -c(y), -z(x), -z(y)])
    ok = s.solve(); nrec = None; brange = None
    if ok:
        m = set(v for v in s.get_model() if v > 0); rec = [x for x in range(n) if c(x) in m]; nrec = len(rec)
        brange = (round(float(bn[rec].min()), 3), round(float(bn[rec].max()), 3)) if rec else None
    s.delete()
    print(f'{f.split("/")[-1]:36s} n {n:5d} T {T} BFIX {BFIX}: bad pairs {len(bad)}; Claim V2 {"HOLDS" if ok else "FAILS"} (recoloured {nrec}, |b| {brange})', flush=True)
