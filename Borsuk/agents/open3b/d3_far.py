r"""d3_far.py - robust D3 / far-only Theorem R (PATCH.md §4).  S_v = far points (|b| >= beta, non-contact) T-far from contact v.
Prints the largest gap (deg) in the b-directions of each S_v (D3: some gap > 90 deg suffices), and the number of valid choices of the
far-only rules: A = class 5 {r} u (S_p ∩ Q_cp) u (S_q ∩ Q_cq); B = all three moved sets (contacts take distinct quarter colours).
Also counts near non-contact points (the rule is only claimed when there are none).  Usage: d3_far.py T beta STEP files..."""
import sys, itertools; sys.path.insert(0, 'Borsuk/agents/open3b')
import numpy as np
import xlib
T, BETA, STEP = float(sys.argv[1]), float(sys.argv[2]), float(sys.argv[3])
def maxgap(a):
    if len(a) == 0: return 360.0
    a = np.sort(a); return float(np.max(np.r_[np.diff(a), a[0] + 360 - a[-1]]))
for f in sys.argv[4:]:
    X = xlib.load(f); n = len(X); ci = xlib.contacts(X)
    if ci is None: print(f'{f}: no contacts'); continue
    Pc, Wb, Pb = xlib.frame(X, ci); b = X @ Pb; bn = np.linalg.norm(b, axis=1); ba = np.degrees(np.arctan2(b[:, 1], b[:, 0])) % 360
    nc = np.ones(n, bool); nc[ci] = False; far = (bn >= BETA) & nc
    E = xlib.far_edges(X, T); adj = np.zeros((n, n), bool); adj[E[:, 0], E[:, 1]] = adj[E[:, 1], E[:, 0]] = True
    S = [far & adj[:, ci[k]] for k in range(3)]
    gaps = [maxgap(ba[s]) for s in S]
    cnt = {'A': 0, 'B': 0}; tot = {'A': 0, 'B': 0}
    for phi in np.arange(0, 90, STEP):
        q = (((ba - phi) % 360) // 90).astype(int)
        for lab in itertools.permutations(range(3)):
            for cc in itertools.permutations(range(4), 2):
                idx = np.flatnonzero((S[lab[0]] & (q == cc[0])) | (S[lab[1]] & (q == cc[1])))
                ok = not adj[np.ix_(idx, idx)].any(); cnt['A'] += ok; tot['A'] += 1
            for cc in itertools.permutations(range(4), 3):
                idx = np.flatnonzero((S[lab[0]] & (q == cc[0])) | (S[lab[1]] & (q == cc[1])) | (S[lab[2]] & (q == cc[2])))
                ok = not adj[np.ix_(idx, idx)].any(); cnt['B'] += ok; tot['B'] += 1
    print(f'{f.split("/")[-1]:42s} n {n:5d} T {T} beta {BETA}: near non-contacts {int((nc & ~far).sum())}; |S_v| {[int(s.sum()) for s in S]}; '
          f'max gaps {[round(g, 1) for g in gaps]} -> D3 {"holds" if max(gaps) > 90 else "FAILS"}; far-only rule A {cnt["A"]}/{tot["A"]}, B {cnt["B"]}/{tot["B"]}', flush=True)
