#!/usr/bin/env python3
"""canon_adv.py - (agent crux) CEGAR adversary against the canonical TRI2 choice (Lemma X'): p = a contact whose shallow
shadow (E < sqrt2) has a gap > 90, Q_1 inside that gap, M_p = deep neighbours of p in Q_1; blocks an unblocked (q, j') by adding
a deep neighbour y of p in Q_1 and z in N(q) in Q_j' with |y - z| = 1, keeping X admissible.  Seeds the set with random
neighbours first.  Usage: canon_adv.py ROUNDS SEED NSEED"""
import sys, os, itertools, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import crux_geo as G
ROUNDS, seed, NSEED = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]); G.seed(seed); rng = G.rng
ETH = 2 ** 0.5
def emat(X, A):
    P = X[:3]; n = len(X); M = np.vstack([P[:, :2].T, np.ones(3)]); mu = np.linalg.solve(M, np.vstack([X[:, :2].T, np.ones(n)])).T
    dl = 1 / 3 - np.sum(X ** 2, 1); pa, nb = G.dirs(X); E = np.full(n, np.inf)
    N = [[y for y in np.flatnonzero(A[k]) if y > 2 and nb[y] > 1e-12] for k in range(3)]
    for k in range(3):
        i, j = [m for m in range(3) if m != k]
        for y in N[k]: E[y] = (mu[y, i] + dl[y]) * (mu[y, j] + dl[y]) / nb[y] ** 2
    return E, N, pa, nb
def canon_open(X):
    A, _ = G.graph(X); E, N, pa, nb = emat(X, A); out = []; anyc = False
    for p_ in range(3):
        sh = [y for y in N[p_] if E[y] < ETH]
        if sh:
            d = np.sort(pa[sh]); dd = np.r_[d, d[0] + 360]; g = np.diff(dd); i0 = int(np.argmax(g)); gap, st = g[i0], dd[i0]
        else: gap, st = 360.0, 0.0
        if gap <= 90: continue
        anyc = True
        for al in np.linspace(st + 1e-3, st + gap - 90 - 1e-3, max(2, int(gap - 90) // 3 + 2)) if gap > 90.01 else [st + 1e-3]:
            q1 = lambda th: (th - al) % 360 < 90
            Mp = [y for y in N[p_] if q1(pa[y])]
            for q_ in range(3):
                if q_ == p_: continue
                for jq in (1, 2, 3):
                    inq = lambda th: int(((th - al) % 360) // 90) == jq
                    Mq = [z for z in N[q_] if inq(pa[z])]
                    if not any(A[y, z] for y in Mp for z in Mq): out.append((p_, q_, al % 360, jq))
    return anyc, out
def ok(z, X): return z is not None and all(np.sum((z - x) ** 2) <= 1 + 1e-12 for x in X)
def deep_nbr(k, arc):
    for _ in range(400):
        t = rng.uniform(0.05, 0.95); d = rng.uniform(0.03, 0.15)
        z = G.nbr(k, t, d, np.radians(rng.uniform(arc[0], arc[1])))
        if z is not None and G.inside(z, 1e-9): return z
    return None
X = G.P.copy()
for _ in range(NSEED):
    k = int(rng.integers(3)); y = G.nbr_in_arc(k, (0, 360))
    if ok(y, X): X = np.vstack([X, y])
stuck = 0
for rd in range(ROUNDS):
    anyc, op = canon_open(X)
    if not anyc: print('no canonical contact (contradicts D3E?)', len(X), flush=True); break
    if not op:
        A, _ = G.graph(X); print('CANON FAILS at round', rd, 'n', len(X), 'TRI2', G.tri2_ok(X, A), flush=True)
        np.save('Borsuk/agents/crux/out/canon_cex_%d.npy' % seed, X); break
    p_, q_, al, jq = op[int(rng.integers(len(op)))]; done = False
    for _ in range(60):
        y = deep_nbr(p_, (al, al + 90))
        if not ok(y, X): continue
        z = G.nbr_adjacent(q_, y, (al + 90 * jq, al + 90 * jq + 90), tries=1500)
        if not ok(z, X): continue
        X = np.vstack([X, y, z]); done = True; break
    if not done: stuck += 1
    if rd % 25 == 0: print('round', rd, 'n', len(X), 'open', len(op), 'stuck', stuck, flush=True)
else:
    A, _ = G.graph(X); print('END n', len(X), 'open', len(canon_open(X)[1]), 'stuck', stuck, 'TRI2', G.tri2_ok(X, A))
np.save('Borsuk/agents/crux/out/canon_last_%d.npy' % seed, X)
