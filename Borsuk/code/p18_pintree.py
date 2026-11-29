#!/usr/bin/env python3
"""P18 pin tree (sampled probe).  Node = root ∩ pinned diametral pairs: K ∋ x, y with |x - y| = 1, x ∈ B(cx, rx), y ∈ B(cy, ry)
=> K ⊂ B(cx, 1 + rx) ∩ B(cy, 1 + ry).  At a node: best fan F on dense samples of the node body (+ pinned centres);
if F's sampled same-cone max < 1 - margin: leaf.  Else: bad pairs of F (same cone, sampled distance >= 1 - delta) are clustered
(radius rc); each cluster = child with that pair pinned; 'F works' is the remaining case (a leaf by definition).
Usage: p18_pintree.py ROOT.json margin delta rc budget seed [ns]"""
import numpy as np, sys, json, time
sys.path.insert(0, 'Borsuk/code')
import rlib
from p6_survey import d2
from p6_cones import rot, SIMP
root = rlib.load_root(sys.argv[1]); margin, delta, rc = float(sys.argv[2]), float(sys.argv[3]), float(sys.argv[4])
budget, seed = int(sys.argv[5]), int(sys.argv[6]); NS = int(sys.argv[7]) if len(sys.argv) > 7 else 5000
rng = np.random.default_rng(seed); RU = root['R']; fanlib = []
halves0 = rlib.node_halves(root, root['init'])
def labels(S, z):
    E = SIMP @ rot(np.asarray(z[:6])).T; return np.argmax((S - z[6:]) @ E.T, axis=1)
t0 = time.time(); stack = [([], 0)]; nodes = leaves = 0; hist = {}; vals = {}; cells_hist = {}
while stack and nodes < budget:
    pins, depth = stack.pop(); nodes += 1
    balls = list(root['balls'])
    for cx, rx, cy, ry in pins: balls += [(cx, (1 + rx) ** 2), (cy, (1 + ry) ** 2)]
    S = rlib.sample(balls, halves0, NS, RU, rng)
    if len(pins): S = np.concatenate([S, np.array([p[0] for p in pins] + [p[2] for p in pins], np.float32)])
    (f, z, kk), Ss, I, J = rlib.bestfan(S, rng, margin, fanlib, lo=min(1 - delta, 1 - margin) - 0.01); DD_ = [rlib.LASTDD[0]]
    vals.setdefault(depth, []).append(round(f, 4))
    if z is None or f < 1 - margin:
        leaves += 1; hist[depth] = hist.get(depth, 0) + 1; continue
    lab = labels(Ss.astype(float), z)
    nb_ = int(np.searchsorted(-DD_[0], -(1 - delta), side='right')) if False else None
    D = DD_[0]; top = np.flatnonzero(D >= 1 - delta); bad = top[lab[I[top]] == lab[J[top]]]
    P = Ss[I[bad]].astype(float); Q = Ss[J[bad]].astype(float)
    # orient pairs consistently (x = the one with larger <., e> for a fixed generic e)
    e = np.array([0.31, 0.47, 0.59, 0.58]); sw = (P @ e) < (Q @ e); P[sw], Q[sw] = Q[sw].copy(), P[sw].copy()
    unassigned = np.ones(len(P), bool); cells = []
    order = np.argsort(-D[bad])
    for i in order:
        if not unassigned[i]: continue
        m = unassigned & (np.linalg.norm(P - P[i], axis=1) <= rc) & (np.linalg.norm(Q - Q[i], axis=1) <= rc)
        idx = np.flatnonzero(m); unassigned[idx] = False
        cx = P[idx].mean(0); cy = Q[idx].mean(0)
        rx = float(np.linalg.norm(P[idx] - cx, axis=1).max()) + delta; ry = float(np.linalg.norm(Q[idx] - cy, axis=1).max()) + delta
        cells.append((cx, rx, cy, ry))
    cells_hist[depth] = cells_hist.get(depth, []) + [len(cells)]
    if not cells: leaves += 1; hist[depth] = hist.get(depth, 0) + 1; continue
    for c in cells: stack.append((pins + [c], depth + 1))
    if nodes % 10 == 0: print(json.dumps({'nodes': nodes, 'leaves': leaves, 'open': len(stack), 'depth': depth, 'f': round(f, 4), 'cells': len(cells), 'sec': round(time.time() - t0)}), flush=True)
print(json.dumps({'done': not stack, 'nodes': nodes, 'leaves': leaves, 'open': len(stack), 'hist': hist,
                  'vals': {k: [min(v), float(np.median(v)), max(v), len(v)] for k, v in vals.items()},
                  'cells': {k: [min(v), float(np.median(v)), max(v)] for k, v in cells_hist.items()}, 'sec': round(time.time() - t0)}), flush=True)
