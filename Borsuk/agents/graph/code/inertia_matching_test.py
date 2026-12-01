#!/usr/bin/env python3
"""Numerical test of the inertia-matching lemma: for a symmetric W >= 0 (entrywise) with zero diagonal whose support is a
triangle-free graph H, is the number of negative eigenvalues of W at most the matching number nu(H)?
Random triangle-free graphs (greedy random edge insertion) + random positive weights; also random weights skewed to extremes.
Usage: inertia_matching_test.py NMAX TRIALS SEED"""
import sys, itertools, numpy as np
from functools import lru_cache
NMAX, T, seed = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3])
rng = np.random.default_rng(seed)
def matching_number(n, adj):
    @lru_cache(maxsize=None)
    def f(mask):
        if mask == 0: return 0
        i = (mask & -mask).bit_length() - 1
        rest = mask & ~(1 << i)
        best = f(rest)
        m = adj[i] & rest
        while m:
            j = (m & -m).bit_length() - 1
            best = max(best, 1 + f(rest & ~(1 << j)))
            m &= m - 1
        return best
    return f((1 << n) - 1)
worst = 0; cnt = 0
for t in range(T):
    n = int(rng.integers(5, NMAX + 1))
    adj = [0] * n; E = []
    pairs = list(itertools.combinations(range(n), 2)); rng.shuffle(pairs)
    p = rng.uniform(0.2, 1.0)
    for (i, j) in pairs:
        if rng.random() > p: continue
        if adj[i] & adj[j]: continue          # would create a triangle
        adj[i] |= 1 << j; adj[j] |= 1 << i; E.append((i, j))
    if not E: continue
    nu = matching_number(n, tuple(adj))
    for rep in range(5):
        W = np.zeros((n, n))
        mode = rep % 3
        for (i, j) in E:
            w = rng.uniform(0, 1) if mode == 0 else (rng.uniform(0, 1) ** 4 if mode == 1 else np.exp(rng.normal(0, 2)))
            W[i, j] = W[j, i] = w
        ev = np.linalg.eigvalsh(W)
        neg = int((ev < -1e-9 * max(1, abs(ev).max())).sum())
        cnt += 1
        if neg - nu > worst or neg > nu:
            worst = max(worst, neg - nu)
            print('VIOLATION' if neg > nu else 'tight', n, len(E), 'neg', neg, 'nu', nu, E if neg > nu else '')
print('checked', cnt, 'max(neg - nu) =', worst)
