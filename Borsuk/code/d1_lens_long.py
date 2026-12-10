#!/usr/bin/env python3
"""Long 5-colouring runs on dumped D1 lens graphs (d1_lens_dump.py npz): tabu (several seeds), then kissat with a time limit,
with symmetry breaking on a greedy clique through root and y.  Appends one JSON line per lens to OUT.
Usage: d1_lens_long.py OUT TL W NW NPZ...   (worker W of NW takes every NW-th file)"""
import os as _paths_os
from tempfile import gettempdir as _paths_tmp
from shutil import which as _paths_which
import sys, json, os, time, subprocess, tempfile, numpy as np
sys.path.insert(0, 'Borsuk/code')
from tabu import colour_tabu
out, TL, W, NW = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]); files = sys.argv[5:][W::NW]
done = set()
if os.path.exists(out):
    for l in open(out):
        try: done.add(json.loads(l)['file'])
        except Exception: pass
K = 5
for fn in files:
    if fn in done: continue
    D = np.load(fn); U, V = D['U'].astype(np.int64), D['V'].astype(np.int64); n = int(D['idx'].shape[0]); root, y = int(D['root']), int(D['y'])
    t0 = time.time(); res = None
    for sd in range(1, 5):
        c, conf = colour_tabu(n, U.astype(np.int32), V.astype(np.int32), K, iters=2000000 * sd, seed=sd)
        if conf == 0:
            assert not np.any(c[U] == c[V]); res = 'SAT_tabu'; break
    if res is None:
        adj = [set() for _ in range(n)]
        for a, b in zip(U.tolist(), V.tolist()): adj[a].add(b); adj[b].add(a)
        cl = [root, y]; cand = adj[root] & adj[y]
        while cand:
            v = max(cand, key=lambda w: len(adj[w] & cand)); cl.append(v); cand &= adj[v]
        cl = cl[:K]
        fd, cnf = tempfile.mkstemp(suffix='.cnf', dir=(_paths_tmp())); os.close(fd)
        with open(cnf, 'w') as f:
            f.write('p cnf %d %d\n' % (K * n, n + K * len(U) + len(cl)))
            base = (K * np.arange(n))[:, None] + np.arange(1, K + 1)[None, :]; np.savetxt(f, np.c_[base, np.zeros(n, np.int64)], fmt='%d')
            for c_ in range(K): np.savetxt(f, np.c_[-(K * U + c_ + 1), -(K * V + c_ + 1), np.zeros(len(U), np.int64)], fmt='%d')
            for i, v in enumerate(cl): f.write('%d 0\n' % (K * v + i + 1))
        try: rc = subprocess.run([(_paths_os.environ.get('KISSAT', _paths_which('kissat') or 'kissat')), '-q', cnf], capture_output=True, text=True, timeout=TL).returncode
        except subprocess.TimeoutExpired: rc = -1
        (os.path.exists(cnf) and os.remove(cnf))
        res = {10: 'SAT', 20: 'UNSAT', -1: 'TIME'}.get(rc, 'ERR%d' % rc)
    with open(out, 'a') as f: f.write(json.dumps({'file': fn, 'n': n, 'edges': int(len(U)), 'result': res, 'sec': round(time.time() - t0, 1)}) + '\n')
