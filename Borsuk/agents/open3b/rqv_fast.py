r"""rqv_fast.py - fast evaluation of Rules A/B (PATCH.md §3) on large sets: only class 5 can contain an edge, so per choice build the
class-5 mask (near part with colour 5 + far points of a part colour that are T-far from a near point of that part) and test it.
Usage: rqv_fast.py T beta STEP files..."""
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
    fap = np.stack([adj[:, near & (part == k)].any(1) & far for k in range(3)], 1)          # far point T-far from near part k
    cnt = {'A': 0, 'B': 0}; tot = {'A': 0, 'B': 0}; c5max = 0
    for phi in np.arange(0, 90, STEP):
        q = (((ba - phi) % 360) // 90).astype(int)
        for rule in 'AB':
            for lab in itertools.permutations(range(3)):
                for cj in itertools.permutations(range(4), 2 if rule == 'A' else 3):
                    c5 = near & (part == lab[2]) if rule == 'A' else np.zeros(n, bool)
                    for t in range(len(cj)): c5 = c5 | (fap[:, lab[t]] & (q == cj[t]))
                    idx = np.flatnonzero(c5); c5max = max(c5max, len(idx))
                    ok = not adj[np.ix_(idx, idx)].any()
                    tot[rule] += 1; cnt[rule] += ok
    print(f'{f.split("/")[-1]:42s} n {n:5d} T {T} beta {BETA}: far {far.sum()}, near {near.sum()}, |E| {len(E)} | rule A valid {cnt["A"]}/{tot["A"]} '
          f'| rule B valid {cnt["B"]}/{tot["B"]} | max class-5 size {c5max}', flush=True)
