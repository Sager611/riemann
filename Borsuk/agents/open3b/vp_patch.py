r"""vp_patch.py - the Voronoi-conflict patch (open3b, PATCH.md §8).  Canonical colouring: nearest contact in W (Voronoi of the
W-projection; ties -> smallest index).  Conflict pairs: same Voronoi part, distance >= T.  Patch(X) := the endpoint with the larger |b|
of every conflict pair (both if equal).  Reports: #conflict pairs, |Patch|, |b| range of the patch, whether G_T[Patch] is bipartite,
and whether the canonical colouring of X minus the patch extends to a 5-colouring of G_T(X) (SAT).  Usage: vp_patch.py T files..."""
import sys; sys.path.insert(0, 'Borsuk/agents/open3b')
import numpy as np
from pysat.solvers import Cadical153
import xlib
T = float(sys.argv[1])
def var(i, c): return int(5 * int(i) + int(c) + 1)
for f in sys.argv[2:]:
    X = xlib.load(f); n = len(X); ci = xlib.contacts(X)
    if ci is None: print(f'{f}: no contacts'); continue
    Pc, Wb, Pb = xlib.frame(X, ci); bn = np.linalg.norm(X @ Pb, axis=1)
    xw = X @ Wb @ Wb.T; dW = np.linalg.norm(xw[:, None, :] - Pc[None, :, :], axis=2); vor = np.argmin(dW, 1); vor[ci] = [0, 1, 2]
    E = xlib.far_edges(X, T)
    conf = E[vor[E[:, 0]] == vor[E[:, 1]]]
    patch = np.zeros(n, bool)
    for i, j in conf:
        if bn[i] >= bn[j]: patch[i] = True
        if bn[j] >= bn[i]: patch[j] = True
    patch[ci] = False
    # bipartite test of G_T[patch]
    idx = np.flatnonzero(patch); pos = {int(v): t for t, v in enumerate(idx)}
    adjl = [[] for _ in idx]
    for i, j in E:
        if patch[i] and patch[j]: adjl[pos[int(i)]].append(pos[int(j)]); adjl[pos[int(j)]].append(pos[int(i)])
    colr = [-1] * len(idx); bip = True
    for s0 in range(len(idx)):
        if colr[s0] >= 0: continue
        colr[s0] = 0; st = [s0]
        while st and bip:
            u = st.pop()
            for v in adjl[u]:
                if colr[v] < 0: colr[v] = 1 - colr[u]; st.append(v)
                elif colr[v] == colr[u]: bip = False; break
    s = Cadical153()
    for i in range(n): s.add_clause([var(i, c) for c in range(5)])
    for i, j in E:
        for c in range(5): s.add_clause([-var(i, c), -var(j, c)])
    ok = s.solve(assumptions=[var(i, vor[i]) for i in range(n) if not patch[i]]); s.delete()
    rng_b = f'{bn[patch].min():.3f}-{bn[patch].max():.3f}' if patch.any() else '-'
    print(f'{f.split("/")[-1]:40s} n {n:5d} T {T}: conflict pairs {len(conf)}, patch {int(patch.sum())} (|b| {rng_b}), G_T[patch] bipartite {bip}; '
          f'Voronoi outside the patch extends {ok}', flush=True)
