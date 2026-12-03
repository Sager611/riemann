#!/usr/bin/env python3
"""Symmetry-reduced polymatroid LP for orthogonal subspace representations of G13 = Cay(Z13, +-{1,5}) in R^D.
r(S) = dim(sum_{v in S} Y_v): normalised, monotone, submodular (elemental Shannon inequalities); orthogonality: additivity
r(S u S') = r(S) + r(S') when all pairs between S and S' are edges (stars, squares).  Any feasible r can be averaged over
Aut(G13) >= {x -> a x + b : a in <5>} without changing sum_v r({v}); so max sum_v r({v}) is attained by an invariant r:
one variable per orbit of subsets.  Output: LP max of sum_v r({v}) subject to r(V) <= D (singletons capped by CAP).
Usage: poly_lp_sym.py D CAP [MAXT] [SQUARES]  (MAXT: max |T| in star additivity, default 4; SQUARES 0/1, default 1)"""
import sys, json, itertools, time
import numpy as np
from scipy.optimize import linprog
D = float(sys.argv[1]); CAP = float(sys.argv[2]); MAXT = int(sys.argv[3]) if len(sys.argv) > 3 else 4; SQ = int(sys.argv[4]) if len(sys.argv) > 4 else 1
n = 13; SS = {1, 5, 8, 12}; NV = 1 << n; FULL = NV - 1
G = [(a, b) for a in (1, 5, 8, 12) for b in range(n)]
perm = [[(a * x + b) % n for x in range(n)] for a, b in G]
def img(m, p):
    out = 0
    for x in range(n):
        if m >> x & 1: out |= 1 << p[x]
    return out
canon = np.zeros(NV, dtype=np.int64)
for m in range(NV): canon[m] = min(img(m, p) for p in perm)
reps = sorted(set(canon.tolist())); idx = {r_: k for k, r_ in enumerate(reps)}; nvar = len(reps)
oid = np.array([idx[c] for c in canon])
t0 = time.time()
rows = set(); A = []; b = []
def addrow(coefs, rhs, store):
    d = {}
    for m, v in coefs:
        if m == 0: continue
        k = int(oid[m]); d[k] = d.get(k, 0.0) + v
    key = tuple(sorted((k, v) for k, v in d.items() if v != 0))
    if not key or (key, rhs) in store: return
    store.add((key, rhs)); A.append(key); b.append(rhs)
ub = set()
for Sm in range(NV):
    out_ = [i for i in range(n) if not Sm >> i & 1]
    for i, j in itertools.combinations(out_, 2):
        addrow([(Sm | 1 << i, -1.0), (Sm | 1 << j, -1.0), (Sm | 1 << i | 1 << j, 1.0), (Sm, 1.0)], 0.0, ub)
for i in range(n): addrow([(FULL ^ 1 << i, 1.0), (FULL, -1.0)], 0.0, ub)
addrow([(FULL, 1.0)], D, ub)
Aub, bub = A, b; A = []; b = []
eq = set()
nb = [[j for j in range(n) if (j - i) % n in SS] for i in range(n)]
for v in range(n):
    for k in range(1, MAXT + 1):
        for T in itertools.combinations(nb[v], k):
            Tm = sum(1 << t for t in T); addrow([(Tm | 1 << v, 1.0), (Tm, -1.0), (1 << v, -1.0)], 0.0, eq)
for v in (range(n) if SQ else []):
    AC = 1 << v | 1 << ((v + 6) % n); BD = 1 << ((v + 1) % n) | 1 << ((v + 5) % n)
    addrow([(AC | BD, 1.0), (AC, -1.0), (BD, -1.0)], 0.0, eq)
Aeq, beq = A, b
def dense(rowsl, nvar):
    M = np.zeros((len(rowsl), nvar))
    for r_, key in enumerate(rowsl):
        for k, v in key: M[r_, k] = v
    return M
Mub = dense(Aub, nvar); Meq = dense(Aeq, nvar)
single = int(oid[1]); full = int(oid[FULL])
c = np.zeros(nvar); c[single] = -n
bounds = [(0, None)] * nvar; bounds[single] = (0, CAP)
res = linprog(c, A_ub=Mub, b_ub=np.array(bub), A_eq=Meq if len(Aeq) else None, b_eq=np.array(beq) if len(Aeq) else None, bounds=bounds, method='highs')
out = {'D': D, 'cap': CAP, 'maxT': MAXT, 'squares': SQ, 'orbits': nvar, 'ub_rows': len(Aub), 'eq_rows': len(Aeq), 'status': int(res.status), 'sec': round(time.time() - t0, 1)}
if res.status == 0:
    out['max_sum_dims'] = float(-res.fun); out['singleton'] = float(res.x[single]); out['rV'] = float(res.x[full])
print(json.dumps(out))
