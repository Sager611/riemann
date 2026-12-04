#!/usr/bin/env python3
"""rows58: minimal number of NON-OBTUSE classes (pairwise <u, v> >= 0) needed to cover finite symmetric point sets on S^2:
chromatic number of the obtuse graph (edges <u, v> < 0), by SAT. Exact for points with exact rational/quadratic coordinates:
here we use integer vectors (exact inner products).  Usage: acute_cover.py"""
import itertools, json, numpy as np
from pysat.solvers import Cadical153
def pts_int(m):
    P = set()
    for v in itertools.product(range(-m, m + 1), repeat=3):
        if v == (0, 0, 0): continue
        g = np.gcd.reduce(np.abs(np.array(v)))
        P.add(tuple(int(x // g) for x in v))
    return sorted(P)
def chi(P, kmax=9):
    P = np.array(P, dtype=np.int64); n = len(P); G = P @ P.T
    E = [(i, j) for i in range(n) for j in range(i + 1, n) if G[i, j] < 0]
    for K in range(2, kmax + 1):
        s = Cadical153(); v = lambda i, c: i * K + c + 1
        for i in range(n): s.add_clause([v(i, c) for c in range(K)])
        for i, j in E:
            for c in range(K): s.add_clause([-v(i, c), -v(j, c)])
        s.add_clause([v(0, 0)])
        ok = s.solve(); s.delete()
        if ok: return K, n, len(E)
    return None, n, len(E)
for m in (1, 2, 3):
    P = pts_int(m)
    print(json.dumps({'grid_m': m, 'chi_obtuse': chi(P)}), flush=True)
