#!/usr/bin/env python3
"""jung8: is the unit graph of a whole pool (ignoring compatibility) 9-colourable with V = 0..7 precoloured?
If yes, every subset is (strongest certificate).  Writes the colouring.  Usage: fullcol.py pool.json [alive.json]"""
import json, sys
from pysat.solvers import Solver
D = json.load(open(sys.argv[1])); n = D['n']
keep = set(json.load(open(sys.argv[2]))['alive']) | set(range(8)) if len(sys.argv) > 2 else set(range(n))
K = 9; S = Solver(name='cd19'); var = lambda v, c: v * K + c + 1
for v in keep:
    S.add_clause([var(v, c) for c in range(K)])
    for c in range(K):
        for d in range(c + 1, K): S.add_clause([-var(v, c), -var(v, d)])
for v in range(8): S.add_clause([var(v, v)])
E = [(i, j) for i, j in D['unit'] if i in keep and j in keep]
for i, j in E:
    for c in range(K): S.add_clause([-var(i, c), -var(j, c)])
ok = S.solve()
out = {'points': len(keep), 'unit_edges': len(E), 'colourable': ok}
if ok:
    mdl = set(l for l in S.get_model() if l > 0)
    col = {v: next(c for c in range(K) if var(v, c) in mdl) for v in keep}
    assert all(col[i] != col[j] for i, j in E) and all(col[v] == v for v in range(8))
    json.dump({str(k): v for k, v in sorted(col.items())}, open(sys.argv[1].replace('.json', '_col.json'), 'w'))
print(json.dumps(out))
sys.exit(0 if ok else 1)
