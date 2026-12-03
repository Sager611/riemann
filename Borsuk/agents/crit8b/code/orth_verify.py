#!/usr/bin/env python3
"""Independent generic verifier for orth_cert.py certificates.  Recomputes Aut(G) (own backtracking search, not networkx),
orbits of vertex subsets, the orbit image of every stated instance (elemental Shannon: ('sub', S, i, j) with i, j not in S,
or ('mono', i); additivity: ('add', S, T) with every pair in S x T an edge and S, T disjoint), checks mu >= 0, pi >= 0 and
the exact identity  LAMBDA x_V - n x_single = sum mu s + sum nu e + sum pi x  in orbit coordinates.  G must be
vertex-transitive (checked).  Conclusion: sum_v dim Y_v <= LAMBDA * dim(sum Y) for orthogonal subspace representations.
Usage: orth_verify.py CERT.json"""
import sys, json, itertools
from fractions import Fraction
c = json.load(open(sys.argv[1])); n = c['nv']; E = {tuple(sorted(e)) for e in c['edges']}
adj = [set() for _ in range(n)]
for a, b in E: adj[a].add(b); adj[b].add(a)
auts = []
def bt(p, used):
    k = len(p)
    if k == n: auts.append(p[:]); return
    for y in range(n):
        if y in used or len(adj[y]) != len(adj[k]): continue
        if all(((x in adj[k]) == (p[x] in adj[y])) for x in range(k)):
            p.append(y); used.add(y); bt(p, used); p.pop(); used.discard(y)
bt([], set())
assert len({p[0] for p in auts}) == n, 'not vertex-transitive'
NV = 1 << n; FULL = NV - 1
def img(m, p):
    o = 0
    for x in range(n):
        if m >> x & 1: o |= 1 << p[x]
    return o
canon = {}
def can(m):
    if m not in canon: canon[m] = min(img(m, p) for p in auts)
    return canon[m]
acc = {}
def addrow(coefs, w):
    for m, v in coefs:
        if m == 0: continue
        k = can(m); acc[k] = acc.get(k, Fraction(0)) + w * v
for inst, w in c['mu']:
    w = Fraction(w); assert w >= 0
    if inst[0] == 'sub':
        _, S, i, j = inst; assert 0 <= S < NV and 0 <= i < n and 0 <= j < n and i != j and not S >> i & 1 and not S >> j & 1
        addrow([(S | 1 << i, 1), (S | 1 << j, 1), (S | 1 << i | 1 << j, -1), (S, -1)], w)
    else:
        _, i = inst; assert 0 <= i < n; addrow([(FULL, 1), (FULL ^ 1 << i, -1)], w)
for inst, w in c['nu']:
    w = Fraction(w); _, S, T = inst
    assert len(set(S)) == len(S) and len(set(T)) == len(T) and S and T and all(0 <= x < n for x in S + T)
    assert not set(S) & set(T) and all((min(a, b), max(a, b)) in E for a in S for b in T)
    Sm = sum(1 << s for s in S); Tm = sum(1 << t for t in T)
    addrow([(Sm | Tm, 1), (Sm, -1), (Tm, -1)], w)
for m, w in c['pi']:
    w = Fraction(w); assert w >= 0 and 0 <= m < NV; k = can(m); acc[k] = acc.get(k, Fraction(0)) + w
lam = Fraction(c['LAMBDA'])
tgt = {can(FULL): lam, can(1): Fraction(-n)}
acc = {k: v for k, v in acc.items() if v != 0}
assert acc == {k: v for k, v in tgt.items() if v != 0}, 'identity fails'
print(json.dumps({'VERDICT': 'CERTIFIED', 'graph': c.get('graph'), 'aut': len(auts), 'LAMBDA': str(lam), 'float': float(lam)}))
