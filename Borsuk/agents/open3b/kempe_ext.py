r"""kempe_ext.py - Kempe-chain greedy for the patch LIST extension PLE(beta, T) (PATCH.md §10): exterior frozen (Voronoi); patch points
coloured in a fixed order (ORDER: 'bdesc' = decreasing |b|, 'bang' = by b-angle, 'rand'); each takes the first free colour of
[own cell, 3, 4, other list colours]; when stuck, one Kempe swap is tried for every colour pair (a, b) of its list: a component of the
{a, b}-subgraph of coloured patch points (all members having both a and b in their lists) that contains every a-neighbour of x and no
b-neighbour is swapped, freeing a.  Reports success / number of Kempe swaps / first failure.  Usage: kempe_ext.py T BETA ORDER files..."""
import sys; sys.path.insert(0, 'Borsuk/agents/open3b')
import numpy as np
import xlib
T, BETA, ORDER = float(sys.argv[1]), float(sys.argv[2]), sys.argv[3]
for f in sys.argv[4:]:
    X = xlib.load(f); n = len(X); ci = xlib.contacts(X)
    if ci is None: ci = xlib.contacts_row(X)
    Pc, Wb, Pb = xlib.frame(X, ci); b = X @ Pb; bn = np.linalg.norm(b, axis=1); ba = np.degrees(np.arctan2(b[:, 1], b[:, 0])) % 360
    xw = X @ Wb @ Wb.T; dW = np.linalg.norm(xw[:, None, :] - Pc[None, :, :], axis=2); vor = np.argmin(dW, 1); vor[ci] = [0, 1, 2]
    nc = np.ones(n, bool); nc[ci] = False; P = nc & (bn > BETA); N = ~P
    E = np.asarray(xlib.far_edges(X, T)); adj = [[] for _ in range(n)]
    for i, j in E: adj[i].append(j); adj[j].append(i)
    col = np.full(n, -1); col[N] = vor[N]
    L = {}
    for i in np.flatnonzero(P):
        L[i] = set(range(5)) - {int(vor[j]) for j in adj[i] if N[j]}
    idx = np.flatnonzero(P)
    if ORDER == 'bdesc': idx = idx[np.argsort(-bn[idx])]
    elif ORDER == 'bang': idx = idx[np.argsort(ba[idx])]
    else: idx = np.random.default_rng(0).permutation(idx)
    swaps = 0; fail = None; stats = []; swapinfo = []
    for x in idx:
        used = {int(col[j]) for j in adj[x] if col[j] >= 0}
        stats.append((len([c for c in (int(vor[x]), 3, 4) if c in used]), len([j for j in adj[x] if col[j] >= 0 and P[j]]), len(L[x] - used)))
        pref = [int(vor[x]), 3, 4] + [c for c in (0, 1, 2) if c != vor[x]]
        free = [c for c in pref if c in L[x] and c not in used]
        if free: col[x] = free[0]; continue
        done = False
        for a in pref:
            if a not in L[x] or done: continue
            for bb in pref:
                if bb == a or bb not in L[x]: continue
                an = [j for j in adj[x] if col[j] == a]; bnb = set(j for j in adj[x] if col[j] == bb)
                if any(not P[j] for j in an): continue           # an exterior a-neighbour cannot be swapped
                comp = set(); stack = list(an); ok = True
                while stack and ok:
                    v = stack.pop()
                    if v in comp: continue
                    if not P[v] or a not in L[v] or bb not in L[v] or v in bnb: ok = False; break
                    comp.add(v)
                    for w in adj[v]:
                        if col[w] in (a, bb) and w not in comp:
                            if not P[w]: ok = False; break      # chain hits a frozen exterior point
                            stack.append(w)
                if ok:
                    for v in comp: col[v] = bb if col[v] == a else a
                    col[x] = a; swaps += 1; done = True; swapinfo.append((a, bb, len(comp), int(vor[x]))); break
        if not done: fail = int(x); break
    bad = sum(1 for i, j in E if col[i] == col[j] and col[i] >= 0)
    from collections import Counter
    st = np.array(stats) if stats else np.zeros((1, 3), int)
    got = Counter(int(col[i]) == int(vor[i]) for i in np.flatnonzero(P))
    extra = f' | blocked-of-{{own,3,4}} hist {dict(sorted(Counter(st[:, 0].tolist()).items()))}, max earlier patch nbrs {st[:, 1].max()}, min free colours {st[:, 2].min()}, own colour kept {got[True]}/{int(P.sum())}'
    print(f'{f.split("/")[-1]:36s} patch {int(P.sum()):5d} order {ORDER}: {"SUCCESS" if fail is None else "STUCK at point %d (|b| %.3f, |u| %.3f)" % (fail, bn[fail], np.linalg.norm(X[fail] @ Wb))} '
          f'Kempe swaps {swaps}; monochromatic edges {bad}' + extra + f' | swaps (a, b, |chain|, own cell): {swapinfo}', flush=True)
