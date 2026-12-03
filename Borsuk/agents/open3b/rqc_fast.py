r"""rqc_fast.py - Rule C (PATCH.md §5): exact Theorem R shape with the forced patch Z2 only.
Contacts: rule A (p -> j, q -> j', r -> 5) or rule B (three distinct quarter colours).  Z2_k (points T-far from both other contacts)
take contact k's colour.  Every other non-contact point takes the closed quarter of its b (rotation phi).  Points of colour c_v that
are T-far from contact v or from a Z2_v point move to colour 5.  Valid iff no edge of G_T inside any class.
Usage: rqc_fast.py T STEP files..."""
import sys, itertools; sys.path.insert(0, 'Borsuk/agents/open3b')
import numpy as np
import xlib
T, STEP = float(sys.argv[1]), float(sys.argv[2])
for f in sys.argv[3:]:
    X = xlib.load(f); n = len(X); ci = xlib.contacts(X)
    if ci is None: print(f'{f}: no contacts'); continue
    Pc, Wb, Pb = xlib.frame(X, ci); b = X @ Pb; ba = np.degrees(np.arctan2(b[:, 1], b[:, 0])) % 360
    E = xlib.far_edges(X, T); adj = np.zeros((n, n), bool); adj[E[:, 0], E[:, 1]] = adj[E[:, 1], E[:, 0]] = True
    farc = adj[:, ci]                                                     # T-far from contact k
    nc = np.ones(n, bool); nc[ci] = False
    z2 = np.full(n, -1)
    for k in range(3):
        o = [m for m in range(3) if m != k]; z2[nc & farc[:, o[0]] & farc[:, o[1]]] = k
    att = np.stack([(farc[:, k] | adj[:, z2 == k].any(1)) for k in range(3)], 1)      # T-far from contact k or from Z2_k
    oth = nc & (z2 < 0)
    cnt = {'A': 0, 'B': 0}; tot = {'A': 0, 'B': 0}; bestbad = {'A': 10 ** 9, 'B': 10 ** 9}; why = {}
    for phi in np.arange(0, 90, STEP):
        q = (((ba - phi) % 360) // 90).astype(int)
        for rule in 'AB':
            for lab in itertools.permutations(range(3)):
                for cj in itertools.permutations(range(4), 2 if rule == 'A' else 3):
                    cc = [4, 4, 4]
                    for t in range(len(cj)): cc[lab[t]] = cj[t]
                    col = np.where(oth, q, 4)
                    for k in range(3): col[ci[k]] = cc[k]; col[z2 == k] = cc[k]
                    for k in range(3):
                        if cc[k] < 4: col[oth & att[:, k] & (q == cc[k])] = 4
                    same = adj & (col[:, None] == col[None, :]); nb = int(same.sum()) // 2
                    tot[rule] += 1; cnt[rule] += nb == 0
                    if nb < bestbad[rule]:
                        bestbad[rule] = nb
                        if nb:
                            I, J = np.nonzero(np.triu(same, 1)); why[rule] = (col[I[0]], I[0], J[0])
    print(f'{f.split("/")[-1]:42s} n {n:5d} T {T}: |Z2| {int((z2 >= 0).sum())} | rule C-A valid {cnt["A"]}/{tot["A"]} (best bad {bestbad["A"]}) | C-B valid {cnt["B"]}/{tot["B"]} (best bad {bestbad["B"]})', flush=True)
