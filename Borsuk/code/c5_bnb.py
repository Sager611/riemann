#!/usr/bin/env python3
"""c(5) (or c(n)) on the integer pool Z^n with entries |x| <= m (primitive vectors, normalised): is there a non-obtuse S
with chi(orthogonality graph) > K?  Symmetry B_n (signed permutations) acts on the pool: x0 runs over representatives
(non-negative, sorted descending), y over Stab(x0)-orbit representatives of x0's orthogonal partners (canonical form:
sorted entries on each block of equal positive x0 entries, sorted |entries| on the zero block).  Each lens
{z : <z, x0> >= 0, <z, y> >= 0} goes to bnb_colour.py (s = 2 on the unit sphere) with forced edge (x0, y).
Usage: c5_bnb.py n m K OUT"""
import os as _paths_os
import sys, json, os, subprocess, itertools, numpy as np
from math import gcd
from functools import reduce
n, m, K, out = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), sys.argv[4]
P = np.array([v for v in itertools.product(range(-m, m + 1), repeat=n) if any(v) and reduce(gcd, [abs(x) for x in v]) == 1], np.int64)
Gi = P @ P.T
done = set()
if os.path.exists(out):
    for l in open(out): d = json.loads(l); done.add((tuple(d['x0']), tuple(d['y'])))
reps0 = sorted({tuple(sorted((abs(int(x)) for x in v), reverse=True)) for v in P}, reverse=True)
idx = {tuple(v): i for i, v in enumerate(P.tolist())}
jobs = []
for r0 in reps0:
    i0 = idx[r0]; x0 = P[i0]
    blocks = {}
    for i, a in enumerate(r0): blocks.setdefault(a, []).append(i)
    def canon(y): return tuple(tuple(sorted(abs(int(y[i])) for i in ix)) if a == 0 else tuple(sorted(int(y[i]) for i in ix)) for a, ix in sorted(blocks.items()))
    NB = np.flatnonzero(Gi[i0] == 0); reps = {}
    for j in NB.tolist(): reps.setdefault(canon(P[j]), j)
    for key, j in reps.items():
        if (tuple(int(x) for x in x0), tuple(int(x) for x in P[j])) in done: continue
        L = np.flatnonzero((Gi[i0] >= 0) & (Gi[j] >= 0)); Ll = L.tolist()
        Vn = P[L] / np.linalg.norm(P[L], axis=1)[:, None]; fn = (_paths_os.environ.get('RIEMANN_PATH_60D466F2D8', 'input-60d466f2d8-%d-%d-%d-%d')) % (n, m, i0, j); np.save(fn, Vn)
        jobs.append({'fn': fn, 's': 2.0, 'K': K, 'F': '%d,%d' % (Ll.index(i0), Ll.index(j)), 'TL': 36000, 'tag': 'c%d_%d_%d_%d' % (n, m, i0, j), 'meta': {'n': n, 'm': m, 'x0': [int(x) for x in x0], 'y': [int(x) for x in P[j]], 'lens': len(L)}})
sys.path.insert(0, 'Borsuk/code')
from bnbpool import run_bnb
def rec_(jb, res):
    with open(out, 'a') as f: f.write(json.dumps(jb['meta'] | {'result': res['result'], 'nodes': res.get('nodes'), 'sec': res.get('sec')}) + chr(10))
print(json.dumps({'lenses': len(jobs)}), flush=True)
import os as _os; _os.environ.setdefault('BNB_SYM', 'B')   # orbital branching (bnb_colour.py); '' disables
run_bnb(jobs, on_result=rec_)
print('done')
