#!/usr/bin/env python3
"""Colour the WHOLE diameter graph of a D1 orbit at a threshold (all pairs at distance exactly s, exact field arithmetic).
A proper K-colouring of it colours every compatible subset, so the threshold has no counterexample.
Usage: d1_orbit_colour.py SET S K ITERS SEEDS"""
import os as _paths_os
import sys, json, time, numpy as np
sys.path.insert(0, 'Borsuk/code')
import d1
from tabu import colour_tabu
name, sv_t, K, ITERS, SEEDS = sys.argv[1], float(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5])
g = name.split(':')[0]
for nm, field, pts, vt in d1.sets_for(g):
    if nm == name: break
d1.set_field(field); X = d1.to_int(pts); wf = d1.WF[field]; n = len(X)
DA, DB = d1.sqd_block(X, 0, 1); vals = DA[0] + DB[0] * wf
k0 = int(np.argmin(np.abs(vals - sv_t))); ka, kb = int(DA[0][k0]), int(DB[0][k0])
UU, VV = [], []
for i0 in range(0, n, 64):
    A, B = d1.sqd_block(X, i0, min(n, i0 + 64)); Eb = (A == ka) & (B == kb)
    ii, jj = np.nonzero(Eb); s_ = jj > ii + i0; UU.append(ii[s_] + i0); VV.append(jj[s_])
U = np.concatenate(UU).astype(np.int32); V = np.concatenate(VV).astype(np.int32)
deg = np.bincount(np.r_[U, V], minlength=n)
print(json.dumps({'set': name, 's': float(vals[k0]), 'n': n, 'edges': int(len(U)), 'deg': [int(deg.min()), int(deg.max())]}), flush=True)
best = None; t0 = time.time()
for sd in range(1, SEEDS + 1):
    c, conf = colour_tabu(n, U, V, K, iters=ITERS, seed=sd, init=(best if best is not None and sd % 2 == 0 else None))
    print(json.dumps({'seed': sd, 'conf': int(conf), 's': round(time.time() - t0, 1)}), flush=True)
    if best is None or conf < bestc: best, bestc = c, conf
    if conf == 0:
        assert not np.any(c[U] == c[V]); np.save((_paths_os.environ.get('RIEMANN_PATH_E572CC5929', 'input-e572cc5929-%s-%d-%d')) % (name.replace(':', ''), int(round(float(vals[k0]))), K), c)
        print(json.dumps({'result': 'COLOURED', 'K': K}), flush=True); break
