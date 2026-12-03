r"""ru2_test.py - canonical Rule U' (PATCH.md §8): Voronoi (W) colouring for |b| < BP, b-quarters for the patch |b| >= BP coloured by
an injective map onto {3, 4, k1, k2} (rotation a), then deterministic repairs:
 R1 patch points of colour k in {k1,k2} that are T-far from the CONTACT p_k -> k3 (unborrowed contact colour) if no T-far partner has
    colour k3, else 3/4;  R2 Voronoi points of colour k in {k1,k2} T-far from a patch point of colour k -> 3/4;
 R3 patch points still T-far from a point of their colour -> k3, else 3/4.   Valid iff no monochromatic T-far pair.
Usage: ru2_test.py T BP STEP files..."""
import sys, itertools; sys.path.insert(0, 'Borsuk/agents/open3b')
import numpy as np
import xlib
T, BP, STEP = float(sys.argv[1]), float(sys.argv[2]), float(sys.argv[3])
R2OPT = [3, 4]
for f in sys.argv[4:]:
    X = xlib.load(f); n = len(X); ci = xlib.contacts(X)
    if ci is None: ci = xlib.contacts_row(X)
    if ci is None: print(f'{f}: no contacts'); continue
    rad = np.linalg.norm(X, axis=1).max()
    Pc, Wb, Pb = xlib.frame(X, ci); b = X @ Pb; bn = np.linalg.norm(b, axis=1); ba = np.degrees(np.arctan2(b[:, 1], b[:, 0])) % 360
    xw = X @ Wb @ Wb.T; dW = np.linalg.norm(xw[:, None, :] - Pc[None, :, :], axis=2); vor = np.argmin(dW, 1); vor[ci] = [0, 1, 2]
    nc = np.ones(n, bool); nc[ci] = False; P = nc & (bn >= BP); V = nc & ~P
    E = xlib.far_edges(X, T); nb = [[] for _ in range(n)]
    for i, j in E: nb[i].append(int(j)); nb[j].append(int(i))
    farc = np.zeros((n, 3), bool)
    for k in range(3):
        for j in nb[ci[k]]: farc[j, k] = True
    maps = []
    for k1, k2 in itertools.permutations(range(3), 2):
        for perm in set(itertools.permutations([3, 4, k1, k2])): maps.append(perm)
    good = 0; tot = 0; best = 10 ** 9; why = {'R1': 0, 'R2': 0, 'R3': 0, 'final': 0}; why_ex = {}
    for a in np.arange(0, 90, STEP):
        q = ((((ba - a) % 360) // 90).astype(int)) % 4
        for mp in maps:
            k3 = [k for k in range(3) if k not in mp][0]; bor = [c for c in mp if c < 3]
            col = vor.copy(); col[P] = np.array(mp)[q[P]]
            def move(i, opts):
                for c in opts:
                    if all(col[j] != c for j in nb[i]): col[i] = c; return True
                return False
            ok = True; stage = None
            for i in np.flatnonzero(P):                                   # R1
                k = col[i]
                if k in bor and farc[i, k]:
                    if not move(i, [k3, 3, 4]): ok = False; stage = ('R1', i); break
            if ok:
                for i in np.flatnonzero(V):                               # R2
                    k = col[i]
                    if k in bor and any(P[j] and col[j] == k for j in nb[i]):
                        if move(i, R2OPT + [k3]): continue
                        # fallback: move the conflicting patch points instead
                        for j in [j for j in nb[i] if P[j] and col[j] == k]:
                            if not move(j, [k3, 3, 4]): ok = False; stage = ('R2', i); break
                        if not ok: break
            if ok:
                for i in np.flatnonzero(P):                               # R3
                    if any(col[j] == col[i] for j in nb[i]):
                        if not move(i, [k3, 3, 4]): ok = False; stage = ('R3', i); break
            if stage: why[stage[0]] += 1; why_ex.setdefault(stage[0], stage[1])
            bad = int(np.count_nonzero(col[E[:, 0]] == col[E[:, 1]])) if ok else 10 ** 6
            tot += 1; good += bad == 0; best = min(best, bad)
            if ok and bad > 0: why['final'] += 1
    print(f'{f.split("/")[-1]:40s} r {rad*rad:.4f} n {n:5d} T {T} BP {BP}: patch {int(P.sum())}; Rule U\' valid {good}/{tot} (best bad {best if best < 10 ** 6 else "stuck"}); failures by step {why}; examples ' + ', '.join(f'{k}: pt {i} |b| {bn[i]:.3f} vor {vor[i]} farc {farc[i].astype(int).tolist()}' for k, i in why_ex.items()), flush=True)
