#!/usr/bin/env python3
"""Exact RV_d certificate from given numerical unit vectors (agent crit8c): round SCALE*U to integers and check, for every edge,
<w_u,w_v> < 0 and d^2 <w_u,w_v>^2 >= |w_u|^2 |w_v|^2 (exact integers).  Output format = crit8b rv_cert.py (verify with
crit8b/code/rv_verify.py).  Usage: rv_from_vecs.py GRAPH.jsonl U.npy SCALE OUT.json"""
import sys, json, numpy as np
fn, ufn, SCALE, OUT = sys.argv[1], sys.argv[2], int(sys.argv[3]), sys.argv[4]
rec = json.loads(open(fn).readline()); N = rec['nv']; E = [tuple(e) for e in rec['edges']]
U = np.load(ufn); assert U.shape[0] == N; d = U.shape[1]
assert np.all(np.isfinite(U))
U = U / np.linalg.norm(U, axis=1)[:, None]
W = [[int(round(x * SCALE)) for x in row] for row in U]
dot = lambda x, y: sum(a * b for a, b in zip(x, y))
worst = 1.0
for a, b in E:
    ip = dot(W[a], W[b]); na = dot(W[a], W[a]); nb = dot(W[b], W[b])
    if not (ip < 0 and d * d * ip * ip >= na * nb): raise SystemExit('FAIL at edge %s' % ((a, b),))
    worst = min(worst, (ip * ip) / (na * nb))
json.dump({'graph': rec.get('name'), 'd': d, 'threshold': '-1/%d' % d, 'scale': SCALE, 'vectors': W, 'edges': [list(e) for e in E],
           'max_edge_cos_numeric': -worst ** 0.5}, open(OUT, 'w'))
print(json.dumps({'ok': True, 'd': d, 'N': N, 'edges': len(E), 'max_edge_cos': -worst ** 0.5}))
