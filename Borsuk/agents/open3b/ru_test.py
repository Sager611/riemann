r"""ru_test.py - Rule U (PATCH.md §8): Voronoi (W) colouring + pole patch coloured by b-arcs with two free colours and borrowed
contact colours.  Canonical: v(x) = nearest contact in W (contacts: own index).  Patch P = non-contacts with |b| >= BP.
Choice: rotation a (grid STEP deg), m arcs of 360/m deg (m = 3 or 4), an injective map arcs -> colours using {3, 4} (free) and
m - 2 borrowed contact colours.  Repair: a non-patch point whose Voronoi colour equals a borrowed colour and which is T-far from a
patch point of that colour moves to a free colour (3 or 4) not used by its T-far partners (greedy).  Valid iff no monochromatic
T-far pair.  Usage: ru_test.py T BP M STEP files..."""
import sys, itertools; sys.path.insert(0, 'Borsuk/agents/open3b')
import numpy as np
import xlib
T, BP, M, STEP = float(sys.argv[1]), float(sys.argv[2]), int(sys.argv[3]), float(sys.argv[4])
for f in sys.argv[5:]:
    X = xlib.load(f); n = len(X); ci = xlib.contacts(X)
    if ci is None: print(f'{f}: no contacts'); continue
    Pc, Wb, Pb = xlib.frame(X, ci); b = X @ Pb; bn = np.linalg.norm(b, axis=1); ba = np.degrees(np.arctan2(b[:, 1], b[:, 0])) % 360
    xw = X @ Wb @ Wb.T; dW = np.linalg.norm(xw[:, None, :] - Pc[None, :, :], axis=2); vor = np.argmin(dW, 1); vor[ci] = [0, 1, 2]
    nc = np.ones(n, bool); nc[ci] = False; P = nc & (bn >= BP)
    E = xlib.far_edges(X, T); nb = [[] for _ in range(n)]
    for i, j in E: nb[i].append(j); nb[j].append(i)
    good = 0; tot = 0; best = 10 ** 9
    maps = []
    for borrowed in itertools.permutations(range(3), M - 2):
        cols = [3, 4] + list(borrowed)
        for perm in set(itertools.permutations(cols)): maps.append(perm)
    for a in np.arange(0, 360 / M, STEP):
        arc = ((((ba - a) % 360) // (360 / M)).astype(int)) % M
        for mp in maps:
            col = vor.copy(); col[P] = np.array(mp)[arc[P]]
            borrowed = [c for c in mp if c < 3]
            ok = True
            for i in np.flatnonzero(~P & nc & np.isin(vor, borrowed)):
                if any(col[j] == col[i] and P[j] for j in nb[i]):
                    used = {col[j] for j in nb[i]}
                    free = [c for c in (3, 4) if c not in used]
                    if not free: ok = False; break
                    col[i] = free[0]
            bad = int(np.count_nonzero(col[E[:, 0]] == col[E[:, 1]])) if ok else 10 ** 6
            tot += 1; good += bad == 0; best = min(best, bad)
    print(f'{f.split("/")[-1]:40s} n {n:5d} T {T} BP {BP} m {M}: patch {int(P.sum())}; valid {good}/{tot} (best bad {best})', flush=True)
