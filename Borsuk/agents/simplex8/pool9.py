#!/usr/bin/env python3
"""simplex8: integer barycentric pools in Omega_n (n = N-1), N coordinates, sum m = d, |m|^2 <= d^2 + 2 d min(0, min m).
Unit distance: |m - m'|^2 = 2 d^2.  Lists: L(m) = {i : |m|^2 < d^2 + 2 d m_i}.  Prints orbit types (sorted patterns),
pool size, list-size histogram.  Usage: pool9.py N d [save.npy]"""
import sys, itertools, json, numpy as np
from collections import Counter
N, d = int(sys.argv[1]), int(sys.argv[2])
lo = -int(0.4 * d) - 1
pats = []
def rec(prefix, rem, slots, maxv):
    if slots == 0:
        if rem == 0: pats.append(tuple(prefix))
        return
    for v in range(min(maxv, rem - lo * (slots - 1)), lo - 1, -1):
        if v * slots < rem: break
        rec(prefix + [v], rem - v, slots - 1, v)
rec([], d, N, d)
good = [p for p in pats if sum(v * v for v in p) <= d * d + 2 * d * min(0, min(p))]
from math import factorial
def norbit(p):
    c = Counter(p); r = factorial(len(p))
    for v in c.values(): r //= factorial(v)
    return r
tot = sum(norbit(p) for p in good)
lists = Counter()
for p in good:
    q = sum(v * v for v in p); L = sum(1 for v in p if q < d * d + 2 * d * v)
    lists[L] += norbit(p)
print(json.dumps({'N': N, 'd': d, 'orbit_types': len(good), 'points': tot, 'list_size_hist': dict(sorted(lists.items()))}))
if len(sys.argv) > 3:
    pts = set()
    for p in good:
        for perm in set(itertools.permutations(p)): pts.add(perm)
    P = np.array(sorted(pts), dtype=np.int64); np.save(sys.argv[3], P); print('saved', P.shape)
