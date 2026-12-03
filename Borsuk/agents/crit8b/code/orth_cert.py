#!/usr/bin/env python3
"""Generic exact certificate for the orthogonal packing bound of a vertex-transitive graph G (agent crit8b):
for every family of subspaces Y_v (v in V(G)) of R^D with Y_v ⊥ Y_w on edges:  sum_v dim Y_v <= LAMBDA * D.
Symmetrised polymatroid LP (elemental Shannon rows + additivity r(S u T) = r(S) + r(T), |S| <= 2, T ⊆ common neighbourhood
of S), solved in floats, then the dual is re-solved exactly over Q on the float support; LAMBDA := smallest rational found.
Usage: orth_cert.py GRAPH.jsonl OUT.json"""
import sys, json, itertools, time
import numpy as np, networkx as nx
from fractions import Fraction
from scipy.optimize import linprog
rec = json.loads(open(sys.argv[1]).readline()); OUT = sys.argv[2]
n = rec['nv']; E = [tuple(e) for e in rec['edges']]
G = nx.Graph(); G.add_nodes_from(range(n)); G.add_edges_from(E)
auts = [[m[i] for i in range(n)] for m in nx.algorithms.isomorphism.GraphMatcher(G, G).isomorphisms_iter()]
NV = 1 << n; FULL = NV - 1
masks = np.arange(NV, dtype=np.int64); canon = masks.copy()
for p in auts:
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
UB = {}
for Sm in range(NV):
    out = [i for i in range(n) if not Sm >> i & 1]
    for i, j in itertools.combinations(out, 2):
        key = row([(Sm | 1 << i, 1), (Sm | 1 << j, 1), (Sm | 1 << i | 1 << j, -1), (Sm, -1)])
        if key and key not in UB: UB[key] = ['sub', int(Sm), i, j]
for i in range(n):
    key = row([(FULL, 1), (FULL ^ 1 << i, -1)])
    if key and key not in UB: UB[key] = ['mono', i]
EQ = {}
adj = [set(G[v]) for v in range(n)]
for k in (1, 2):
    for S in itertools.combinations(range(n), k):
        cn = sorted(set.intersection(*[adj[s] for s in S]) - set(S))
        Sm = sum(1 << s for s in S)
        for t in range(1, len(cn) + 1):
            for T in itertools.combinations(cn, t):
                Tm = sum(1 << x for x in T); key = row([(Sm | Tm, 1), (Sm, -1), (Tm, -1)])
                if key and key not in EQ: EQ[key] = ['add', list(S), list(T)]
UBl = list(UB.items()); EQl = list(EQ.items())
single = int(oid[1]); full = int(oid[FULL])
Aub = np.zeros((len(UBl) + 1, nvar)); bub = np.zeros(len(UBl) + 1)
for r_, (key, _) in enumerate(UBl):
    for k, v in key: Aub[r_, k] = -v
Aub[-1, full] = 1; bub[-1] = 1
Aeq = np.zeros((len(EQl), nvar))
for r_, (key, _) in enumerate(EQl):
    for k, v in key: Aeq[r_, k] = v
c = np.zeros(nvar); c[single] = -n
res = linprog(c, A_ub=Aub, b_ub=bub, A_eq=Aeq, b_eq=np.zeros(len(EQl)), bounds=[(0, None)] * nvar, method='highs')
lam_f = -res.fun; yd = -res.ineqlin.marginals; zd = -res.eqlin.marginals; pd = res.lower.marginals
sU = [r_ for r_ in range(len(UBl)) if yd[r_] > 1e-9]; sE = [r_ for r_ in range(len(EQl)) if abs(zd[r_]) > 1e-9]
sL = [k for k in range(nvar) if pd[k] > 1e-9]
unk = [('mu', r_) for r_ in sU] + [('nu', r_) for r_ in sE] + [('pi', k) for k in sL] + [('lam', 0)]
fl = [yd[r_] if t == 'mu' else zd[r_] if t == 'nu' else pd[r_] if t == 'pi' else lam_f for t, r_ in unk]
M = [[Fraction(0)] * (len(unk) + 1) for _ in range(nvar)]
for col, (t, r_) in enumerate(unk):
    if t == 'mu':
        for k, v in UBl[r_][0]: M[k][col] += v
    elif t == 'nu':
        for k, v in EQl[r_][0]: M[k][col] += v
    elif t == 'pi': M[r_][col] += 1
    else: M[full][col] -= 1
M[single][-1] += -n
A = [r[:] for r in M]; piv = []; rr = 0
for col in range(len(unk)):
    p = next((i for i in range(rr, nvar) if A[i][col] != 0), None)
    if p is None: continue
    A[rr], A[p] = A[p], A[rr]; pv = A[rr][col]; A[rr] = [x / pv for x in A[rr]]
    for i in range(nvar):
        if i != rr and A[i][col] != 0:
            f = A[i][col]; A[i] = [a - f * b for a, b in zip(A[i], A[rr])]
    piv.append(col); rr += 1
    if rr == nvar: break
free = [col for col in range(len(unk)) if col not in piv]
sol = [None] * len(unk)
for col in free: sol[col] = Fraction(fl[col]).limit_denominator(10 ** 6)
for i, col in enumerate(piv): sol[col] = A[i][-1] - sum(A[i][f] * sol[f] for f in free)
signs = all(sol[i] >= 0 for i, (t, _) in enumerate(unk) if t in ('mu', 'pi'))
chk = [Fraction(0)] * nvar
for col, (t, r_) in enumerate(unk):
    if t == 'mu':
        for k, v in UBl[r_][0]: chk[k] += sol[col] * v
    elif t == 'nu':
        for k, v in EQl[r_][0]: chk[k] += sol[col] * v
    elif t == 'pi': chk[r_] += sol[col]
lam = sol[-1]; tgt = [Fraction(0)] * nvar; tgt[full] += lam; tgt[single] -= n
ok = signs and chk == tgt and all(A[i][-1] == 0 for i in range(rr, nvar))
cert = {'graph': rec.get('name'), 'nv': n, 'edges': [list(e) for e in E], 'LAMBDA': str(lam), 'ok': ok,
        'mu': [[UBl[r_][1], str(sol[col])] for col, (t, r_) in enumerate(unk) if t == 'mu' and sol[col] != 0],
        'nu': [[EQl[r_][1], str(sol[col])] for col, (t, r_) in enumerate(unk) if t == 'nu' and sol[col] != 0],
        'pi': [[int(reps[r_]), str(sol[col])] for col, (t, r_) in enumerate(unk) if t == 'pi' and sol[col] != 0]}
json.dump(cert, open(OUT, 'w'))
print(json.dumps({'graph': rec.get('name'), 'aut': len(auts), 'lambda_float': lam_f, 'LAMBDA': str(lam), 'exact_ok': ok, 'n_mu': len(cert['mu']), 'n_nu': len(cert['nu']), 'n_pi': len(cert['pi'])}))
