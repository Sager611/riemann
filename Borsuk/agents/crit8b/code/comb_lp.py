#!/usr/bin/env python3
"""Combined Lorentzian/affine polymatroid LP for realisations of G13 blow-ups in R^8 (agent crit8b).
x(S) = r_L(S) = dim span of the Lorentzian lift vectors m_u (Gram M = J - D) of the points of blocks S  (<= 10 overall);
y(S) = beta(S) = [b in span_L(S)] (b the null vector with <m_u, b> = 1 for all u), so r_A(S) = x(S) - y(S) is the
homogenised affine rank (1 + dim aff), <= 9 overall.  Facts used: x and x - y are polymatroids (elemental Shannon rows),
y is monotone in [0,1], y = 0 on cliques of blocks (their span is positive definite, b is null), x additive on joined
pairs whose one side is a single block (stars; that side is positive definite so the orthogonal spans meet in 0);
optionally (SQUARES=1) also on squares.  Symmetrised over x -> a x + b.  Maximise 13 * x(single).
Usage: comb_lp.py SQUARES [DL DA]   (DL = bound on x(V), default 10; DA = bound on x(V) - y(V), default 9)"""
import sys, json, itertools
import numpy as np
from scipy.optimize import linprog
SQ = int(sys.argv[1]); DL = float(sys.argv[2]) if len(sys.argv) > 2 else 10.0; DA = float(sys.argv[3]) if len(sys.argv) > 3 else 9.0
n = 13; SS = {1, 5, 8, 12}; NV = 1 << n; FULL = NV - 1
perm = [[(a * x + b) % n for x in range(n)] for a in (1, 5, 8, 12) for b in range(n)]
masks = np.arange(NV, dtype=np.int64); canon = masks.copy()
for p in perm:
    im = np.zeros(NV, dtype=np.int64)
    for x in range(n): im |= ((masks >> x) & 1) << p[x]
    canon = np.minimum(canon, im)
reps, oid = np.unique(canon, return_inverse=True); m = len(reps)
def lin(coefs):
    d = {}
    for mk, v in coefs:
        if mk == 0: continue
        k = int(oid[mk]); d[k] = d.get(k, 0) + v
    return {k: v for k, v in d.items() if v != 0}
UBr = []; EQr = []
def ub(dx, dy, rhs): UBr.append((dx, dy, rhs))
def eq(dx, dy, rhs): EQr.append((dx, dy, rhs))
seen = set()
for Sm in range(NV):
    out = [i for i in range(n) if not Sm >> i & 1]
    for i, j in itertools.combinations(out, 2):
        d = lin([(Sm | 1 << i, -1), (Sm | 1 << j, -1), (Sm | 1 << i | 1 << j, 1), (Sm, 1)])   # -(s) <= 0
        key = tuple(sorted(d.items()))
        if not d or key in seen: continue
        seen.add(key)
        ub(d, {}, 0.0)                                   # Shannon for x
        ub(d, {k: -v for k, v in d.items()}, 0.0)       # Shannon for x - y
    for i in out:
        d = lin([(Sm, 1), (Sm | 1 << i, -1)])            # y(S) - y(S+i) <= 0
        key = ('y',) + tuple(sorted(d.items()))
        if d and key not in seen: seen.add(key); ub({}, d, 0.0)
for i in range(n):
    d = lin([(FULL ^ 1 << i, 1), (FULL, -1)])
    ub(d, {}, 0.0); ub(d, {k: -v for k, v in d.items()}, 0.0)
adj = [set(j for j in range(n) if (j - i) % n in SS) for i in range(n)]
for v in range(n):
    nb = sorted(adj[v])
    for t in range(1, 5):
        for T in itertools.combinations(nb, t):
            Tm = sum(1 << w for w in T); d = lin([(Tm | 1 << v, 1), (Tm, -1), (1 << v, -1)])
            if d: eq(d, {}, 0.0)
if SQ:
    for v in range(n):
        AC = 1 << v | 1 << ((v + 6) % n); BD = 1 << ((v + 1) % n) | 1 << ((v + 5) % n)
        d = lin([(AC | BD, 1), (AC, -1), (BD, -1)])
        if d: eq(d, {}, 0.0)
# y = 0 on cliques of blocks: singletons and edges
eq({}, lin([(1, 1)]), 0.0); eq({}, lin([(1 | 2, 1)]), 0.0)
single = int(oid[1]); full = int(oid[FULL])
ub({full: 1}, {}, DL); ub({full: 1}, {full: -1}, DA)
nvar = 2 * m
import scipy.sparse as sp
def mat(rows):
    R = []; C = []; V = []; b = np.zeros(len(rows))
    for r_, (dx, dy, rhs) in enumerate(rows):
        for k, v in dx.items(): R.append(r_); C.append(k); V.append(v)
        for k, v in dy.items(): R.append(r_); C.append(m + k); V.append(v)
        b[r_] = rhs
    return sp.csr_matrix((V, (R, C)), shape=(len(rows), nvar)), b
Aub, bub = mat(UBr); Aeq, beq = mat(EQr)
bounds = [(0, None)] * m + [(0, 1)] * m
c = np.zeros(nvar); c[single] = -13
res = linprog(c, A_ub=Aub, b_ub=bub, A_eq=Aeq, b_eq=beq, bounds=bounds, method='highs')
out = {'squares': SQ, 'DL': DL, 'DA': DA, 'status': int(res.status), 'max_sum': float(-res.fun) if res.status == 0 else None}
if res.status == 0: out['x_V'] = float(res.x[full]); out['y_V'] = float(res.x[m + full])
print(json.dumps(out))
