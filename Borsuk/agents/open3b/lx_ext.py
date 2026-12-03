r"""lx_ext.py - strict patch extension (review 0813): near points (|b| < BP) keep the W-Voronoi colour (contacts their own index);
the patch P = {non-contacts, |b| >= BP} gets lists L(x) = {3, 4} ∪ {k : x not T-far from any near point of colour k}; is G_T(P)
L-colourable?  (SAT.)  Prints list-size histogram and the edges inside P by b-angle.
Usage: lx_ext.py T BP files..."""
import sys; sys.path.insert(0, 'Borsuk/agents/open3b')
import numpy as np
from collections import Counter
from pysat.solvers import Cadical153
import xlib
T, BP = float(sys.argv[1]), float(sys.argv[2])
def var(i, c): return int(5 * int(i) + int(c) + 1)
for f in sys.argv[3:]:
    X = xlib.load(f); n = len(X); ci = xlib.contacts(X)
    if ci is None: ci = xlib.contacts_row(X)
    if ci is None or len(ci) < 3: print(f, 'no contacts'); continue
    Pc, Wb, Pb = xlib.frame(X, ci); b = X @ Pb; bn = np.linalg.norm(b, axis=1); ba = np.degrees(np.arctan2(b[:, 1], b[:, 0])) % 360
    xw = X @ Wb @ Wb.T; dW = np.linalg.norm(xw[:, None, :] - Pc[None, :, :], axis=2); vor = np.argmin(dW, 1); vor[ci] = [0, 1, 2]
    nc = np.ones(n, bool); nc[ci] = False; P = nc & (bn >= BP); N = ~P
    col = np.full(n, -1); col[N] = vor[N]
    E = xlib.far_edges(X, T)
    bad_near = sum(1 for i, j in E if N[i] and N[j] and col[i] == col[j])
    L = {int(i): {3, 4, 0, 1, 2} for i in np.flatnonzero(P)}
    for i, j in E:
        if P[i] and N[j]: L[int(i)].discard(int(col[j]))
        if P[j] and N[i]: L[int(j)].discard(int(col[i]))
    hist = Counter(len(v) for v in L.values())
    PP = [(int(i), int(j)) for i, j in E if P[i] and P[j]]
    angs = [min(abs(ba[i] - ba[j]) % 360, 360 - abs(ba[i] - ba[j]) % 360) for i, j in PP]
    s = Cadical153()
    for i, l in L.items(): s.add_clause([var(i, c) for c in l])
    for i, j in PP:
        for c in range(5): s.add_clause([-var(i, c), -var(j, c)])
    ok = s.solve(); s.delete()
    print(f'{f.split("/")[-1]:40s} n {n:5d} T {T} BP {BP}: near conflicts {bad_near}; patch {int(P.sum())}; |L| hist {dict(sorted(hist.items()))}; '
          f'patch edges {len(PP)} (min b-angle {min(angs) if angs else 0:.1f}); EXTENDS {ok}', flush=True)
