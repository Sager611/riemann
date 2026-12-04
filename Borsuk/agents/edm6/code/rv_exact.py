#!/usr/bin/env python3
"""edm6: exact certificate that n vectors in R^d (rational, not normalised) have a far graph F (cos <= -t - eta) with alpha(F) <= k.
cos(u,v) <= -c  <=>  <a,b> < 0 and <a,b>^2 >= c^2 |a|^2 |b|^2   (exact rationals, c = t + eta rational).
Usage: rv_exact.py VEC.npy d k t eta DEN OUT.json
Rounds VEC to rationals with denominator DEN, checks every far pair exactly, then alpha(F) <= k exactly (exhaustive over
(k+1)-subsets: each must contain a far pair)."""
import sys, json, itertools
from fractions import Fraction as F
import numpy as np
fn, d, k = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]); t = F(sys.argv[4]); eta = F(sys.argv[5]); DEN = int(sys.argv[6]); OUT = sys.argv[7]
U = np.load(fn); n = len(U); assert U.shape[1] == d
U = U / np.linalg.norm(U, axis=1)[:, None]
A = [[F(int(round(x * DEN)), DEN) for x in row] for row in U]
c = t + eta
ip = lambda a, b: sum(x * y for x, y in zip(a, b))
nr = [ip(a, a) for a in A]
far = {}
for u in range(n):
    for v in range(u + 1, n):
        g = ip(A[u], A[v])
        far[(u, v)] = (g < 0) and (g * g >= c * c * nr[u] * nr[v])
bad = [Q for Q in itertools.combinations(range(n), k + 1) if not any(far[(a, b)] for a, b in itertools.combinations(Q, 2))]
res = {'n': n, 'd': d, 'k': k, 't': str(t), 'eta': str(eta), 'far_pairs': sum(far.values()), 'independent_(k+1)_sets': len(bad),
       'alpha_le_k': len(bad) == 0}
json.dump({'vectors': [[str(x) for x in row] for row in A], 'result': res}, open(OUT, 'w'))
print(json.dumps(res))
