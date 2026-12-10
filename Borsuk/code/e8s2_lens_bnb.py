#!/usr/bin/env python3
"""E8 second shell (2160 vectors, scaled by 2: norm 16) at inner product THR, target chi >= K + 1 (K = 9).
Symmetry W(D8) (permutations, even sign changes); exact orbit canon: sorted |entries| (+ parity of minus signs when no
entry is 0); Stab(x0)-canon of y: per block of equal signed x0 entries (x0 != 0) sorted y*sign, zero block sorted |y|
(+ parity of minus signs there when that part of y has no zero).  Lenses {z: <z,x0> >= THR, <z,y> >= THR} -> bnb_colour.py.
Usage: e8s2_lens_bnb.py THR K OUT"""
import os as _paths_os
import sys, json, os, subprocess, itertools, numpy as np
sys.path.insert(0, 'Borsuk/code')
THR, K, out = int(sys.argv[1]), int(sys.argv[2]), sys.argv[3]
R = set()
ax = range(-4, 5)
for v in itertools.product(ax, repeat=8):
    if sum(x * x for x in v) != 16: continue
    if not (all(x % 2 == 0 for x in v) or all(x % 2 for x in v)) or sum(v) % 4: continue
    R.add(v)
V = np.array(sorted(R), np.int64); assert len(V) == 2160, len(V); G = V @ V.T; s2 = 32 - 2 * THR
def ocanon(x):
    k = tuple(sorted(abs(a) for a in x))
    return k + ((sum(1 for a in x if a < 0) % 2,) if all(a != 0 for a in x) else ())
def canon(x0, y):
    blocks = {}
    for k, a in enumerate(x0): blocks.setdefault(a, []).append(k)
    key = []
    for a, ix in sorted(blocks.items()):
        if a != 0: key.append(tuple(sorted(y[k] for k in ix)))
        else:
            key.append(tuple(sorted(abs(y[k]) for k in ix)))
            if all(y[k] != 0 for k in ix): key.append(sum(1 for k in ix if y[k] < 0) % 2)
    return tuple(key)
idx = {tuple(v): i for i, v in enumerate(V.tolist())}
orbs = {}
for v in V.tolist(): orbs.setdefault(ocanon(v), v)
done = set()
if os.path.exists(out):
    for l in open(out): d = json.loads(l); done.add((d['THR'], tuple(d['x0']), tuple(d['y'])))
jobs = []
for oc, x0 in sorted(orbs.items()):
    i0 = idx[tuple(x0)]; NB = np.flatnonzero(G[i0] == THR); reps = {}
    for j in NB.tolist(): reps.setdefault(canon(x0, V[j].tolist()), j)
    print(json.dumps({'THR': THR, 'x0': x0, 'deg': len(NB), 'reps': len(reps)}), flush=True)
    for key, j in reps.items():
        if (THR, tuple(x0), tuple(V[j].tolist())) in done: continue
        L = np.flatnonzero((G[i0] >= THR) & (G[j] >= THR)); Ll = L.tolist()
        fn = (_paths_os.environ.get('RIEMANN_PATH_0ED4CB80F0', 'input-0ed4cb80f0-%d-%d-%d')) % (THR, i0, j); np.save(fn, V[L].astype(float))
        jobs.append({'fn': fn, 's': s2, 'K': K, 'F': '%d,%d' % (Ll.index(i0), Ll.index(j)), 'TL': int(os.environ.get('BNB_TL', '72000')), 'tag': 'e8s2_%d_%d_%d' % (THR, i0, j), 'meta': {'THR': THR, 'x0': list(x0), 'y': V[j].tolist(), 'lens': len(L)}})
from bnbpool import run_bnb
def rec_(jb, res):
    with open(out, 'a') as f: f.write(json.dumps(jb['meta'] | {'result': res['result'], 'nodes': res.get('nodes'), 'sec': res.get('sec'), 'err': res.get('err', '')}) + chr(10))
import os as _os; _os.environ.setdefault('BNB_SYM', 'D')   # orbital branching (bnb_colour.py); '' disables
run_bnb(jobs, on_result=rec_)
