#!/usr/bin/env python3
"""Whole-union colouring of a D1 orbit union X = O1 u t*O2 (H4 orbits etc.) at squared diameter s: edges = pairs at
squared distance s (tolerance 1e-7, float coordinates from exact Q(sqrt5) orbits); X itself may have larger diameter.
Tabu (several seeds), then kissat with K = 5 and a fixed-colour clique.  COLOURED = every subset of X with diameter
sqrt(s) is 5-colourable (dead threshold).  Usage: d1_union_whole.py O1 O2 t s TL"""
import os as _paths_os
from shutil import which as _paths_which
import sys, json, os, subprocess, tempfile, time, numpy as np
from fractions import Fraction
sys.path.insert(0, 'Borsuk/code')
from tabu import colour_tabu
O1, O2, t, s, TL = sys.argv[1], sys.argv[2], float(Fraction(sys.argv[3])), float(sys.argv[4]), int(sys.argv[5]); K = 5; t0 = time.time()
A = np.load((_paths_os.environ.get('RIEMANN_PATH_248014B78E', 'input-248014b78e-%s')) % O1.replace(':', '_')); B = np.load((_paths_os.environ.get('RIEMANN_PATH_248014B78E', 'input-248014b78e-%s')) % O2.replace(':', '_')) * t
X = np.vstack([A, B]); n = len(X); nr = (X * X).sum(1); U, V = [], []; dmax = 0.0
sn = None   # exact (float) value nearest to the rounded s
for a in range(0, n, 500):
    D = nr[a:a + 500, None] + nr[None, :] - 2 * X[a:a + 500] @ X.T; c_ = D.flat[np.argmin(np.abs(D - s))]
    if sn is None or abs(c_ - s) < abs(sn - s): sn = float(c_)
s = sn
for a in range(0, n, 500):
    D = nr[a:a + 500, None] + nr[None, :] - 2 * X[a:a + 500] @ X.T; dmax = max(dmax, D.max())
    i_, j_ = np.nonzero(np.abs(D - s) < 1e-7); k = j_ > i_ + a; U.append(i_[k] + a); V.append(j_[k])
U = np.concatenate(U); V = np.concatenate(V)
out = {'O1': O1, 'O2': O2, 't': sys.argv[3], 's': s, 'n': n, 'edges': int(len(U)), 'diam2': float(dmax)}
# the s-graph of the whole union contains the diameter graph of every subset of diameter sqrt(s): colouring it kills them all
best = None
for sd in range(1, 6):
    c, conf = colour_tabu(n, U, V, K, iters=2000000, seed=sd); best = conf if best is None else min(best, conf)
    if conf == 0: assert not np.any(c[U] == c[V]); out['result'] = 'COLOURED'; out['by'] = 'tabu'; break
if best:
    adj = [set() for _ in range(n)]
    for a, b in zip(U.tolist(), V.tolist()): adj[a].add(b); adj[b].add(a)
    v0 = max(range(n), key=lambda v: len(adj[v])); cl = [v0]; cand = set(adj[v0])
    while cand:
        w = max(cand, key=lambda v: len(adj[v] & cand)); cl.append(w); cand &= adj[w]
    fd, fn = tempfile.mkstemp(suffix='.cnf'); os.close(fd)
    with open(fn, 'w') as f:
        f.write('p cnf %d %d\n' % (n * K, n + len(U) * K + len(cl)))
        for v in range(n): f.write(' '.join(str(v * K + c + 1) for c in range(K)) + ' 0\n')
        for a, b in zip(U.tolist(), V.tolist()):
            for c in range(K): f.write('-%d -%d 0\n' % (a * K + c + 1, b * K + c + 1))
        for i, v in enumerate(cl[:K]): f.write('%d 0\n' % (v * K + i + 1))
    r = subprocess.run(['bash', (_paths_os.environ.get('RIEMANN_PATH_800FC4CD4A', 'input-800fc4cd4a.sh')), '290', str(TL), (_paths_os.environ.get('KISSAT', _paths_which('kissat') or 'kissat')), '-q', fn], capture_output=True, text=True)
    rc = r.returncode
    if rc == 10:
        lits = [int(x) for l in r.stdout.split('\n') if l.startswith('v') for x in l.split()[1:]]
        col = np.full(n, -1)
        for L in lits:
            if L > 0: col[(L - 1) // K] = (L - 1) % K
        assert (col >= 0).all() and not np.any(col[U] == col[V]); out['result'] = 'COLOURED'; out['by'] = 'kissat'
    else: out['result'] = {20: 'UNSAT_WHOLE'}.get(rc, 'TIME'); out['clique'] = len(cl)
    os.remove(fn)
out['tabu_best'] = int(best); out['sec'] = round(time.time() - t0, 1); print(json.dumps(out), flush=True)
