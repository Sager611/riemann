#!/usr/bin/env python3
"""Polymatroid LP bound for orthogonal subspace representations of G13 = Cay(Z13, +-{1,5}) in R^D (memory-lean).
r(S) = dim(sum of Y_v, v in S): normalised, monotone, submodular; orthogonality gives additivity r(S u S') = r(S) + r(S')
whenever every pair between S and S' is an edge (stars N[v], squares {v,v+6} x {v+1,v+5}).
MODE max: maximise sum_v r({v}) with r({v}) <= 3, r(V) <= D.  MODE fixed DIMS: feasibility with r({v}) = d_v.
Usage: poly_lp.py D MODE [DIMS]"""
import sys, json, itertools, time
import numpy as np, scipy.sparse as sp
from scipy.optimize import linprog
D = float(sys.argv[1]); mode = sys.argv[2]
n = 13; S = {1, 5, 8, 12}; NV = 1 << n; FULL = NV - 1
t0 = time.time()
allm = np.arange(NV, dtype=np.int64)
R = []; C = []; V = []; nrow = 0
for i in range(n):
    for j in range(i + 1, n):
        base = allm[((allm >> i) & 1) == 0]; base = base[((base >> j) & 1) == 0]
        k = len(base); rid = np.arange(nrow, nrow + k)
        for col, val in ((base | (1 << i), -1.0), (base | (1 << j), -1.0), (base | (1 << i) | (1 << j), 1.0), (base, 1.0)):
            m = col != 0
            R.append(rid[m]); C.append(col[m]); V.append(np.full(m.sum(), val))
        nrow += k
b_ub = [0.0] * nrow
for i in range(n):
    R.append(np.array([nrow, nrow])); C.append(np.array([FULL ^ (1 << i), FULL])); V.append(np.array([1.0, -1.0])); b_ub.append(0.0); nrow += 1
R.append(np.array([nrow])); C.append(np.array([FULL])); V.append(np.array([1.0])); b_ub.append(D); nrow += 1
A_ub = sp.csr_matrix((np.concatenate(V), (np.concatenate(R), np.concatenate(C))), shape=(nrow, NV))
del R, C, V
adj = [[(j - i) % n in S for j in range(n)] for i in range(n)]
nb = [[j for j in range(n) if adj[i][j]] for i in range(n)]
er = []; ec = []; ev = []; b_eq = []; q = 0
def add_eq(coefs):
    global q
    for c, v in coefs:
        if c: er.append(q); ec.append(c); ev.append(v)
    b_eq.append(0.0); q += 1
for v in range(n):
    for k in range(1, 5):
        for T in itertools.combinations(nb[v], k):
            Tm = sum(1 << t for t in T); add_eq([(Tm | 1 << v, 1.0), (Tm, -1.0), (1 << v, -1.0)])
for v in range(n):
    AC = 1 << v | 1 << ((v + 6) % n); BD = 1 << ((v + 1) % n) | 1 << ((v + 5) % n)
    add_eq([(AC | BD, 1.0), (AC, -1.0), (BD, -1.0)])
A_eq = sp.csr_matrix((ev, (er, ec)), shape=(q, NV))
lo = np.zeros(NV); hi = np.full(NV, np.inf); hi[0] = 0
c = np.zeros(NV)
if mode == 'max':
    for v in range(n): c[1 << v] = -1.0; hi[1 << v] = 3
else:
    dims = [float(x) for x in sys.argv[3].split(',')]
    for v in range(n): lo[1 << v] = hi[1 << v] = dims[v]
res = linprog(c, A_ub=A_ub, b_ub=np.array(b_ub), A_eq=A_eq, b_eq=np.array(b_eq), bounds=np.column_stack([lo, hi]), method='highs')
out = {'D': D, 'mode': mode, 'status': int(res.status), 'msg': res.message[:90], 'rows_ub': nrow, 'rows_eq': q, 'sec': round(time.time() - t0, 1)}
if res.status == 0:
    out['obj'] = float(-res.fun) if mode == 'max' else 0.0
    out['singletons'] = [round(float(res.x[1 << v]), 4) for v in range(n)]
print(json.dumps(out))
