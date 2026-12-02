"""fantest.py — Procrustes-aligned regular fan (apex o) on adversary configurations from frontier runs (agent low5). NUMERICAL."""
import json, sys, numpy as np, math, collections
sys.path.insert(0, '.')
from geom5 import simplex_dirs, fan_cells, bary0
from fd import cells_diam2
U5 = simplex_dirs()
def procrustes(P):
    Ph = P / np.linalg.norm(P, axis=1, keepdims=True)
    M = Ph.T @ U5; Uu, _, Vt = np.linalg.svd(M); Q = Uu @ Vt
    return Q
rows = [json.loads(l) for l in open('aws/frontier1.jsonl') if l.startswith('{')]
best = collections.defaultdict(lambda: (-1, None))
for t in rows:
    k = (round(t['r'], 4), t['d0'], t['rule'])
    if t['val'] > best[k][0]: best[k] = (t['val'], t)
sel = sys.argv[1:] and [float(x) for x in sys.argv[1:]] or [1/3]
for (r, d0, rule), (v, t) in sorted(best.items()):
    if not any(abs(r - s) < 1e-3 for s in sel) or rule not in ('cc', 'powd:0.15'): continue
    P = np.array(t['P']); Q = procrustes(P)
    w, _, _ = cells_diam2(P, t['r'], fan_cells(U5 @ Q.T), None, nstart=24, iters=30, seed=3)
    ang = np.degrees(np.arccos(np.clip(np.sum((P / np.linalg.norm(P, axis=1, keepdims=True)) * (U5 @ Q.T), 1), -1, 1)))
    print(f"r={r} d0={d0} {rule}: rule {v:.4f}  procrustes fan {w.max():.4f}  max angle to fan dir {ang.max():.2f} deg  lam {np.round(bary0(P),3)}")
