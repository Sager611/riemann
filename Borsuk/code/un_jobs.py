#!/usr/bin/env python3
"""Job list for un_bnb.py: n = 5..8, base vectors, scalings; kind d only when a vector has no zero entry."""
import itertools
scal = [(1, 1), (1, 2), (2, 1), (2, 3), (3, 2)]
for n in (5, 6, 7, 8):
    base = [(1, 1) + (0,) * (n - 2), (1, 1, 1) + (0,) * (n - 3), (1, 1, 1, 1) + (0,) * (n - 4), (1,) * n, (2, 1) + (0,) * (n - 2), (2, 1, 1) + (0,) * (n - 3), (2,) + (1,) * (n - 1)]
    for i, j in itertools.combinations_with_replacement(range(len(base)), 2):
        v1, v2 = base[i], base[j]
        for p, q in scal:
            if i == j and p == q: continue
            if i == j and (p, q) in ((1, 2), (2, 3)): continue   # symmetric duplicates of (2,1), (3,2)
            kinds = ['b'] + (['d'] if (0 not in v1 or 0 not in v2) else [])
            for kd in kinds:
                print(kd, ','.join(map(str, v1)), ','.join(map(str, v2)), p, q)
