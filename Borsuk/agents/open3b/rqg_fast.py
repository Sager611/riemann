r"""rqg_fast.py - Rule G (PATCH.md §5): Theorem R shape with SHIFTED quarters on the near slab.
Contacts: a map contact -> colour (rule A: one contact -> 5, two -> distinct quarter colours; rule B: three distinct quarter colours).
Z2_k -> contact k's colour.  Far points (|b| >= beta): quarter q(b).  Near non-Z2 points (|b| < beta): (q(b) + s) mod 4, shift s per X
(PER = 0: one shift for all; PER = 1: one shift per Voronoi part).  Moves: points of colour c_k (quarter colour) T-far from contact k or
Z2_k -> colour 5.  Valid iff no edge of G_T inside a class.  Usage: rqg_fast.py T beta STEP PER files..."""
import sys, itertools; sys.path.insert(0, 'Borsuk/agents/open3b')
import numpy as np
import xlib
T, BETA, STEP, PER = float(sys.argv[1]), float(sys.argv[2]), float(sys.argv[3]), int(sys.argv[4])
MAPS = [m for m in itertools.product(range(5), repeat=3) if len(set(m)) == 3 and sum(c == 4 for c in m) <= 1]
for f in sys.argv[5:]:
    X = xlib.load(f); n = len(X); ci = xlib.contacts(X)
    if ci is None: print(f'{f}: no contacts'); continue
    Pc, Wb, Pb = xlib.frame(X, ci); b = X @ Pb; bn = np.linalg.norm(b, axis=1); ba = np.degrees(np.arctan2(b[:, 1], b[:, 0])) % 360
    A = np.vstack([Pc.T, np.ones(3)]); mu = np.linalg.lstsq(A, np.vstack([(X @ Wb @ Wb.T).T, np.ones(n)]), rcond=None)[0].T
    part = np.argmax(mu, 1)
    E = xlib.far_edges(X, T); adj = np.zeros((n, n), bool); adj[E[:, 0], E[:, 1]] = adj[E[:, 1], E[:, 0]] = True
    farc = adj[:, ci]; nc = np.ones(n, bool); nc[ci] = False
    z2 = np.full(n, -1)
    for k in range(3):
        o = [m for m in range(3) if m != k]; z2[nc & farc[:, o[0]] & farc[:, o[1]]] = k
    att = np.stack([(farc[:, k] | adj[:, z2 == k].any(1)) for k in range(3)], 1)
    oth = nc & (z2 < 0); near = oth & (bn < BETA); farp = oth & ~near
    SH = list(itertools.product(range(4), repeat=3)) if PER else [(s, s, s) for s in range(4)]
    good = 0; tot = 0; best = 10 ** 9; goodsh = set()
    for phi in np.arange(0, 90, STEP):
        q = (((ba - phi) % 360) // 90).astype(int)
        for sh in SH:
            qs = np.where(near, (q + np.array(sh)[part]) % 4, q)
            for m in MAPS:
                col = np.where(oth, qs, 4)
                for k in range(3): col[ci[k]] = m[k]; col[z2 == k] = m[k]
                for k in range(3):
                    if m[k] < 4: col[oth & att[:, k] & (qs == m[k])] = 4
                nb = int(np.count_nonzero(col[E[:, 0]] == col[E[:, 1]]))
                tot += 1; good += nb == 0; best = min(best, nb)
                if nb == 0: goodsh.add(sh)
    print(f'{f.split("/")[-1]:42s} n {n:5d} T {T} beta {BETA} PER {PER}: near {int(near.sum())}, |Z2| {int((z2 >= 0).sum())} | valid {good}/{tot} (best bad {best}); shifts that work: {sorted(goodsh)[:8]}{"..." if len(goodsh) > 8 else ""}', flush=True)
