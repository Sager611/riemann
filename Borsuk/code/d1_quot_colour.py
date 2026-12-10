#!/usr/bin/env python3
"""Quotient colourings for a D1 orbit threshold: map each point of the orbit O (e.g. H4:0123) to the nearest point of a
smaller orbit O_w (equivariant if every fibre has the same size), build the quotient graph (images of diametral pairs);
if no diametral pair has a single image and the quotient is K-colourable, the pullback colours O's diameter graph.
Usage: d1_quot_colour.py SET S K ITERS"""
import os as _paths_os
import sys, json, time, numpy as np
sys.path.insert(0, 'Borsuk/code')
import d1
from tabu import colour_tabu
name, sv_t, K, ITERS = sys.argv[1], float(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4])
g = name.split(':')[0]
sets = {nm: (field, pts) for nm, field, pts, vt in d1.sets_for(g)}
field, pts = sets[name]; d1.set_field(field); X = d1.to_int(pts); wf = d1.WF[field]; n = len(X)
DA, DB = d1.sqd_block(X, 0, 1); vals = DA[0] + DB[0] * wf
k0 = int(np.argmin(np.abs(vals - sv_t))); ka, kb = int(DA[0][k0]), int(DB[0][k0])
UU, VV = [], []
for i0 in range(0, n, 64):
    A, B = d1.sqd_block(X, i0, min(n, i0 + 64)); Eb = (A == ka) & (B == kb)
    ii, jj = np.nonzero(Eb); s_ = jj > ii + i0; UU.append(ii[s_] + i0); VV.append(jj[s_])
U = np.concatenate(UU); V = np.concatenate(VV)
def fl(P): return np.array([[float(u.a) + float(u.b) * wf for u in q] for q in P])
Xf = fl(pts); Xf /= np.linalg.norm(Xf, axis=1, keepdims=True)
for wn, (wfld, wpts) in sets.items():
    W = fl(wpts); W /= np.linalg.norm(W, axis=1, keepdims=True)
    if len(W) >= n: continue
    img = np.argmax(Xf @ W.T, axis=1); fib = np.bincount(img, minlength=len(W))
    uniform = fib.min() == fib.max()
    loops = int(np.sum(img[U] == img[V]))
    res = {'target': wn, 'm': len(W), 'fibre': [int(fib.min()), int(fib.max())], 'loops': loops}
    if uniform and loops == 0:
        e = np.unique(np.sort(np.c_[img[U], img[V]], axis=1), axis=0)
        best = None
        for sd in range(1, 5):
            c, conf = colour_tabu(len(W), e[:, 0].astype(np.int32), e[:, 1].astype(np.int32), K, iters=ITERS, seed=sd)
            if best is None or conf < best: best = conf
            if conf == 0:
                full = c[img]; assert not np.any(full[U] == full[V])
                np.save((_paths_os.environ.get('RIEMANN_PATH_3C62AEBBA3', 'input-3c62aebba3-%s-%d-%s')) % (name.replace(':', ''), int(round(float(vals[k0]))), wn.replace(':', '')), full); break
        res |= {'q_edges': int(len(e)), 'best_conf': int(best)}
    print(json.dumps(res), flush=True)
