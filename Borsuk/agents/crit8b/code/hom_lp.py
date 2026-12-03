#!/usr/bin/env python3
"""Polymatroid LP for the HOMOGENISED AFFINE RANK of a realisation (agent crit8b).
For points X ⊂ R^d, r(S) := 1 + dim aff(points of blocks in S) is a polymatroid (linear rank of (x,1) in R^{d+1}),
r(block) = block size (regular simplex), r(V) <= d + 1.  For point sets A, B with all cross distances 1 (join),
r(A ∪ B) = r(A) + r(B) - [c_A = c_B] (c = centre of the sphere of A in aff A); for two single blocks (regular simplex
union) the defect is 0.  Model: exact additivity for single-block pairs (edges); for larger joined pairs only
r(S ∪ T) >= r(S) + r(T) - SLACK.  Symmetrised over Aut(G13) as in poly_lp_sym.py.
Usage: hom_lp.py D SLACK MAXS   (MAXS: max size of S in additivity instances, 1 or 2)"""
import sys, json, itertools, time
import numpy as np
from scipy.optimize import linprog
D = float(sys.argv[1]); SLACK = float(sys.argv[2]); MAXS = int(sys.argv[3])
n = 13; SS = {1, 5, 8, 12}; NV = 1 << n; FULL = NV - 1
perm = [[(a * x + b) % n for x in range(n)] for a in (1, 5, 8, 12) for b in range(n)]
masks = np.arange(NV, dtype=np.int64); canon = masks.copy()
for p in perm:
    im = np.zeros(NV, dtype=np.int64)
    for x in range(n): im |= ((masks >> x) & 1) << p[x]
    canon = np.minimum(canon, im)
reps, oid = np.unique(canon, return_inverse=True); nvar = len(reps)
def row(coefs):
    d = {}
    for m, v in coefs:
        if m == 0: continue
        k = int(oid[m]); d[k] = d.get(k, 0) + v
    return tuple(sorted((k, v) for k, v in d.items() if v != 0))
UB = set()
for Sm in range(NV):
    out = [i for i in range(n) if not Sm >> i & 1]
    for i, j in itertools.combinations(out, 2):
        UB.add((row([(Sm | 1 << i, -1), (Sm | 1 << j, -1), (Sm | 1 << i | 1 << j, 1), (Sm, 1)]), 0.0))
for i in range(n): UB.add((row([(FULL ^ 1 << i, 1), (FULL, -1)]), 0.0))
EQ = set(); REL = set()
adj = [set(j for j in range(n) if (j - i) % n in SS) for i in range(n)]
for k in range(1, MAXS + 1):
    for S in itertools.combinations(range(n), k):
        cn = sorted(set.intersection(*[adj[s] for s in S]) - set(S))
        Sm = sum(1 << s for s in S)
        for t in range(1, len(cn) + 1):
            for T in itertools.combinations(cn, t):
                Tm = sum(1 << x for x in T); key = row([(Sm | Tm, 1), (Sm, -1), (Tm, -1)])
                if not key: continue
                if k == 1 and t == 1: EQ.add(key)
                else: REL.add(key)     # r(S u T) - r(S) - r(T) >= -SLACK  ->  -(...) <= SLACK
for key in REL: UB.add((tuple((k, -v) for k, v in key), SLACK))
UB = list(UB); EQ = list(EQ)
Mub = np.zeros((len(UB) + 1, nvar)); bub = np.zeros(len(UB) + 1)
for r_, (key, rhs) in enumerate(UB):
    for k, v in key: Mub[r_, k] = v
    bub[r_] = rhs
full = int(oid[FULL]); Mub[-1, full] = 1; bub[-1] = D
Meq = np.zeros((len(EQ), nvar))
for r_, key in enumerate(EQ):
    for k, v in key: Meq[r_, k] = v
single = int(oid[1]); c = np.zeros(nvar); c[single] = -n
res = linprog(c, A_ub=Mub, b_ub=bub, A_eq=Meq, b_eq=np.zeros(len(EQ)), bounds=[(0, None)] * nvar, method='highs')
print(json.dumps({'D': D, 'slack': SLACK, 'maxS': MAXS, 'eq': len(EQ), 'rel': len(REL), 'status': int(res.status), 'max_sum': float(-res.fun) if res.status == 0 else None}))
