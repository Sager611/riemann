#!/usr/bin/env python3
"""Support complexes for a hypothetical admissible map CP^2 -> Delta^8 (9 labels), complex analogue of external #156 Thm 4.3:
facets are 5-sets; every triple is a face; no two facets meet in exactly one label (a common perpendicular line would have no
label); every 4-set lies in an even number of facets (mod-2 cycle).  SAT search over the 126 candidate facets."""
import itertools, json, sys
from pysat.solvers import Solver
from pysat.card import CardEnc, EncType
L = range(9); F5 = list(itertools.combinations(L, 5)); idx = {f: i + 1 for i, f in enumerate(F5)}
s = Solver(name='cd153'); ncl = 0
for T in itertools.combinations(L, 3):
    s.add_clause([idx[f] for f in F5 if set(T) <= set(f)]); ncl += 1
for a, b in itertools.combinations(F5, 2):
    if len(set(a) & set(b)) == 1: s.add_clause([-idx[a], -idx[b]]); ncl += 1
for Q in itertools.combinations(L, 4):
    vs = [idx[tuple(sorted(Q + (v,)))] for v in L if v not in Q]
    for k in range(len(vs) + 1):
        if k % 2 == 1:
            for comb in itertools.combinations(range(len(vs)), k):
                cl = [(-vs[i] if i in comb else vs[i]) for i in range(len(vs))]; s.add_clause(cl); ncl += 1
print('clauses', ncl)
sols = 0; found = []
while s.solve():
    m = s.get_model(); ch = [F5[i - 1] for i in m if i > 0 and i <= len(F5)]
    found.append(ch); sols += 1
    s.add_clause([-(idx[f]) for f in ch])
    if sols >= 50: break
print('solutions', sols, 'facet counts', sorted(set(len(c) for c in found)))
if found: print(json.dumps(found[0]))
