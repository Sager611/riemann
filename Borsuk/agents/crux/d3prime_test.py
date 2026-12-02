#!/usr/bin/env python3
"""d3prime_test.py - test Claim D3': for some ordered pair (v, w) of contacts, the b-directions of the neighbours of v that have
an edge to a neighbour of w miss a half-open quarter.  Runs on saved sets (npy) or on fresh tri_rule_test-style sets.
Usage: d3prime_test.py FILE.npy [FILE2.npy ...]"""
import sys, numpy as np
def check(X):
    P = X[:3]; n = len(X)
    D2 = np.sum((X[:, None] - X[None]) ** 2, 2); A = np.abs(D2 - 1) < 1e-9; np.fill_diagonal(A, False)
    b = X[:, 2:]; nb = np.linalg.norm(b, axis=1); pa = np.degrees(np.arctan2(b[:, 1], b[:, 0])) % 360
    N = [[y for y in np.flatnonzero(A[k]) if y > 2 and nb[y] > 1e-12] for k in range(3)]
    res = {}
    for v in range(3):
        for w in range(3):
            if v == w: continue
            L = [y for y in N[v] if any(A[y, z] for z in N[w])]
            d = np.sort(pa[L]) if L else np.array([])
            g = 360.0 if len(d) == 0 else float(np.max(np.diff(np.r_[d, d[0] + 360])))
            res[(v, w)] = (len(L), round(g, 1))
    dense = [k for k in range(3) if N[k] and np.max(np.diff(np.r_[np.sort(pa[N[k]]), np.sort(pa[N[k]])[0] + 360])) <= 90]
    ok = any(g > 90 for (_, g) in res.values())
    return ok, res, dense
for f in sys.argv[1:]:
    X = np.load(f, allow_pickle=True)
    if X.dtype == object or X.ndim == 3:
        cnt = [0, 0]
        for i, Y in enumerate(X):
            ok, res, dense = check(np.array(Y, float)); cnt[0] += 1; cnt[1] += ok
            if not ok: print('D3PRIME FAILS', f, i, dense, res)
        print(f, 'sets', cnt[0], 'D3prime holds', cnt[1]); continue
    if False:
        for i, Y in enumerate(X): ok, res, dense = check(Y); print(f, i, 'D3prime', ok, 'dense', dense, res)
    else:
        ok, res, dense = check(X); print(f, 'n', len(X), 'D3prime', ok, 'dense contacts', dense, res)
