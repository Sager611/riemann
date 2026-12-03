r"""rqv_test.py - explicit 'Theorem R with margin' rules (open3b, PATCH.md).  Far points (|b| >= beta): closed quarter of b (rotation phi)
-> colour 0..3.  Near points (|b| < beta, incl. contacts): Voronoi part argmax_k mu_k (nearest contact in W).
 Rule A (Theorem R shape): parts p, q -> quarter colours j != j', part r -> colour 4; far points of colour j (j') that are T-far from a
   near point of part p (q) are MOVED to colour 4.
 Rule B: parts p, q, r -> distinct quarter colours j, j', j''; conflicting far points of those colours are moved to colour 4.
For each X: number of choices (labelling, phi grid, colour assignment) giving a valid colouring of G_T(X); and the best (fewest bad edges).
Usage: rqv_test.py T beta STEP files..."""
import sys, itertools; sys.path.insert(0, 'Borsuk/agents/open3b')
import numpy as np
import xlib
T, BETA, STEP = float(sys.argv[1]), float(sys.argv[2]), float(sys.argv[3])
for f in sys.argv[4:]:
    X = xlib.load(f); n = len(X); ci = xlib.contacts(X)
    if ci is None: print(f'{f}: no contacts'); continue
    Pc, Wb, Pb = xlib.frame(X, ci)
    b = X @ Pb; bn = np.linalg.norm(b, axis=1); ba = np.degrees(np.arctan2(b[:, 1], b[:, 0])) % 360
    far = bn >= BETA; near = ~far
    A = np.vstack([Pc.T, np.ones(3)]); mu = np.linalg.lstsq(A, np.vstack([(X @ Wb @ Wb.T).T, np.ones(n)]), rcond=None)[0].T
    part = np.argmax(mu, 1); part[ci] = [0, 1, 2]
    E = xlib.far_edges(X, T); adj = np.zeros((n, n), bool); adj[E[:, 0], E[:, 1]] = adj[E[:, 1], E[:, 0]] = True
    cnt = {'A': 0, 'B': 0}; tot = {'A': 0, 'B': 0}; bestbad = {'A': 10 ** 9, 'B': 10 ** 9}
    for phi in np.arange(0, 90, STEP):
        q = (((ba - phi) % 360) // 90).astype(int)
        for rule in 'AB':
            for lab in itertools.permutations(range(3)):
                cols = itertools.permutations(range(4), 2 if rule == 'A' else 3)
                for cj in cols:
                    col = np.where(far, q, -1)
                    for t, kpart in enumerate(lab[:len(cj)]):
                        col[near & (part == kpart)] = cj[t]
                    if rule == 'A': col[near & (part == lab[2])] = 4
                    for t, kpart in enumerate(lab[:len(cj)]):
                        nz = np.flatnonzero(near & (part == kpart))
                        mv = far & (q == cj[t]) & adj[:, nz].any(1)
                        col[mv] = 4
                    bad = int(np.sum(adj & (col[:, None] == col[None, :]))) // 2
                    tot[rule] += 1; cnt[rule] += bad == 0; bestbad[rule] = min(bestbad[rule], bad)
    print(f'{f.split("/")[-1]:40s} n {n:5d} T {T} beta {BETA}: far {far.sum()}, near {near.sum()} | rule A valid {cnt["A"]}/{tot["A"]} (best bad {bestbad["A"]}) '
          f'| rule B valid {cnt["B"]}/{tot["B"]} (best bad {bestbad["B"]})', flush=True)
