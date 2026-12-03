r"""rqe_fast.py (mode E: d0 >= 0; mode F: d0 < 0 means rho0 = -d0) - hybrid Rule E (PATCH.md §5): Rule C (Z2 canonical, quarters for the rest) except DEEP near points
(|b| < beta and depth delta >= d0), which take the colour of their Voronoi part (nearest contact in W), as in Rules A/B.
Moves: points of colour c_v (a quarter colour) that are T-far from contact v, from Z2_v or from a deep near point of part v -> colour 5.
Valid iff no edge of G_T inside any class.  Usage: rqe_fast.py T beta d0 STEP files..."""
import sys, itertools; sys.path.insert(0, 'Borsuk/agents/open3b')
import numpy as np
import xlib
T, BETA, D0, STEP = float(sys.argv[1]), float(sys.argv[2]), float(sys.argv[3]), float(sys.argv[4])
for f in sys.argv[5:]:
    X = xlib.load(f); n = len(X); ci = xlib.contacts(X)
    if ci is None: print(f'{f}: no contacts'); continue
    Pc, Wb, Pb = xlib.frame(X, ci); b = X @ Pb; bn = np.linalg.norm(b, axis=1); ba = np.degrees(np.arctan2(b[:, 1], b[:, 0])) % 360
    A = np.vstack([Pc.T, np.ones(3)]); mu = np.linalg.lstsq(A, np.vstack([(X @ Wb @ Wb.T).T, np.ones(n)]), rcond=None)[0].T
    part = np.argmax(mu, 1); delta = 1 / 3 - np.sum(X * X, 1)
    E = xlib.far_edges(X, T); adj = np.zeros((n, n), bool); adj[E[:, 0], E[:, 1]] = adj[E[:, 1], E[:, 0]] = True
    farc = adj[:, ci]; nc = np.ones(n, bool); nc[ci] = False
    z2 = np.full(n, -1)
    for k in range(3):
        o = [m for m in range(3) if m != k]; z2[nc & farc[:, o[0]] & farc[:, o[1]]] = k
    if D0 >= 0: dn = nc & (z2 < 0) & (bn < BETA) & (delta >= D0)              # mode E: deep near points -> Voronoi colour
    else:                                                                     # mode F: points within rho0 = -D0 of a contact -> its colour
        dcon = np.sqrt(np.maximum(((X[:, None] - Pc[None]) ** 2).sum(-1), 0)); dn = nc & (z2 < 0) & (dcon.min(1) <= -D0); part = np.argmin(dcon, 1)
    grp = np.where(z2 >= 0, z2, np.where(dn, part, -1))                     # contact-attached group
    att = np.stack([(farc[:, k] | adj[:, grp == k].any(1)) for k in range(3)], 1)
    oth = nc & (grp < 0)
    cnt = {'A': 0, 'B': 0}; tot = {'A': 0, 'B': 0}; bestbad = {'A': 10 ** 9, 'B': 10 ** 9}
    for phi in np.arange(0, 90, STEP):
        q = (((ba - phi) % 360) // 90).astype(int)
        for rule in 'AB':
            for lab in itertools.permutations(range(3)):
                for cj in itertools.permutations(range(4), 2 if rule == 'A' else 3):
                    cc = [4, 4, 4]
                    for t in range(len(cj)): cc[lab[t]] = cj[t]
                    col = np.where(oth, q, 4)
                    for k in range(3): col[ci[k]] = cc[k]; col[grp == k] = cc[k]
                    for k in range(3):
                        if cc[k] < 4: col[oth & att[:, k] & (q == cc[k])] = 4
                    nb = int(np.count_nonzero(col[E[:, 0]] == col[E[:, 1]]))
                    tot[rule] += 1; cnt[rule] += nb == 0; bestbad[rule] = min(bestbad[rule], nb)
    print(f'{f.split("/")[-1]:42s} n {n:5d} T {T} beta {BETA} d0 {D0}: |Z2| {int((z2 >= 0).sum())}, deep near {int(dn.sum())} | E-A valid {cnt["A"]}/{tot["A"]} (best bad {bestbad["A"]}) | E-B valid {cnt["B"]}/{tot["B"]} (best bad {bestbad["B"]})', flush=True)
