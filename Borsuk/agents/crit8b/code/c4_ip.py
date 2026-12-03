#!/usr/bin/env python3
"""Integer feasibility of the C4/intersection inequalities for subspace orthogonal representations of G13 in R^D.
Variables i4[a] = dim(Y_a ∩ Y_{a+4}), i6[a] = dim(Y_a ∩ Y_{a+6}).
(a) C4 lemma on squares (v, v+1, v+6, v+5): i6[v] + i4[v+1] >= d_v + d_{v+1} + d_{v+5} + d_{v+6} - D
(b) i4[a] + i4[a-4] <= d_a ; i6[a] + i6[a-6] <= d_a  (orthogonal intersections inside Y_a)
(c) 0 <= i4[a] <= min(d_a, d_{a+4}), 0 <= i6[a] <= min(d_a, d_{a+6}).
Usage: c4_ip.py DIMS(comma, 13 entries) D"""
import sys, itertools, json
from scipy.optimize import milp, LinearConstraint, Bounds
import numpy as np
d = [int(x) for x in sys.argv[1].split(',')]; D = int(sys.argv[2]); n = 13
nv = 2 * n  # i4[0..12], i6[0..12]
I4 = lambda a: a % n; I6 = lambda a: n + a % n
A = []; lb = []; ub = []
for v in range(n):
    row = np.zeros(nv); row[I6(v)] += 1; row[I4(v + 1)] += 1
    A.append(row); lb.append(d[v] + d[(v + 1) % n] + d[(v + 5) % n] + d[(v + 6) % n] - D); ub.append(np.inf)
for a in range(n):
    row = np.zeros(nv); row[I4(a)] += 1; row[I4(a - 4)] += 1; A.append(row); lb.append(-np.inf); ub.append(d[a])
    row = np.zeros(nv); row[I6(a)] += 1; row[I6(a - 6)] += 1; A.append(row); lb.append(-np.inf); ub.append(d[a])
lo = np.zeros(nv); hi = np.array([min(d[a], d[(a + 4) % n]) for a in range(n)] + [min(d[a], d[(a + 6) % n]) for a in range(n)], float)
res = milp(c=np.zeros(nv), constraints=LinearConstraint(np.array(A), lb, ub), integrality=np.ones(nv), bounds=Bounds(lo, hi))
resLP = milp(c=np.zeros(nv), constraints=LinearConstraint(np.array(A), lb, ub), integrality=np.zeros(nv), bounds=Bounds(lo, hi))
print(json.dumps({'dims': d, 'sum': sum(d), 'D': D, 'IP_feasible': bool(res.success), 'LP_feasible': bool(resLP.success), 'x': None if not res.success else [int(round(x)) for x in res.x]}))
