#!/usr/bin/env python3
"""Exact colouring checks with SAT (python-sat, CaDiCaL).  A found colouring is re-checked edge by edge.
Usage: crit_check.py GRAPH.jsonl K MODE   MODE: col (is K-colourable?), edges (G - e K-colourable for each edge?),
       verts (G - v K-colourable for each vertex?)   [--budget CONFLICTS]"""
import sys, json, time
from pysat.solvers import Cadical153
fn, K, mode = sys.argv[1], int(sys.argv[2]), sys.argv[3]
BUD = int(sys.argv[sys.argv.index('--budget') + 1]) if '--budget' in sys.argv else 0
rec = json.loads(open(fn).readline()); N = rec['nv']; E = [tuple(e) for e in rec['edges']]
def solve(N, E, K, skipv=None):
    var = lambda v, c: v * K + c + 1
    s = Cadical153()
    for v in range(N):
        if v == skipv: continue
        s.add_clause([var(v, c) for c in range(K)])
    for a, b in E:
        if skipv in (a, b): continue
        for c in range(K): s.add_clause([-var(a, c), -var(b, c)])
    # symmetry breaking: first vertex colour 0
    first = 0 if skipv != 0 else 1
    s.add_clause([var(first, 0)])
    if BUD:
        s.conf_budget(BUD); r = s.solve_limited()
    else:
        r = s.solve()
    col = None
    if r:
        m = set(x for x in s.get_model() if x > 0)
        col = [next((c for c in range(K) if var(v, c) in m), -1) for v in range(N)]
        for a, b in E:
            if skipv in (a, b): continue
            assert col[a] != col[b]
    s.delete()
    return r, col
t0 = time.time()
if mode == 'col':
    r, col = solve(N, E, K)
    print(json.dumps({'graph': rec.get('name'), 'K': K, 'colourable': r, 'colouring': col, 'sec': round(time.time() - t0, 2)}))
elif mode == 'edges':
    res = []
    for i, e in enumerate(E):
        E2 = E[:i] + E[i + 1:]
        r, col = solve(N, E2, K)
        res.append(r)
    bad = [list(E[i]) for i, r in enumerate(res) if r is not True]
    print(json.dumps({'graph': rec.get('name'), 'K': K, 'edges': len(E), 'critical_edges': sum(1 for r in res if r is True), 'noncritical_or_unknown': bad[:20], 'n_bad': len(bad), 'sec': round(time.time() - t0, 2)}))
elif mode == 'verts':
    res = []
    for v in range(N):
        r, col = solve(N, E, K, skipv=v)
        res.append(r)
    print(json.dumps({'graph': rec.get('name'), 'K': K, 'verts': N, 'critical_verts': sum(1 for r in res if r is True), 'res': [None if r is None else bool(r) for r in res], 'sec': round(time.time() - t0, 2)}))
