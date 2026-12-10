#!/usr/bin/env python3
"""eps-orthogonality graph on N points of CP^2 (edges: |<z,w>|^2 < eps); 9-colourable?  A closed 9-cover of CP^2 without
orthogonal pairs has a margin eps0 > 0 and colours every eps-graph with eps < eps0; conversely a 9-colouring of the whole
eps-graph gives one (closures).  Usage: cp2_net.py SEED N EPS K TL"""
import os as _paths_os
from tempfile import gettempdir as _paths_tmp
from shutil import which as _paths_which
import numpy as np, sys, json, os, subprocess, tempfile, time
sys.path.insert(0, 'Borsuk/code')
from tabu import colour_tabu
seed, N, eps, K, TL = int(sys.argv[1]), int(sys.argv[2]), float(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5])
rng = np.random.default_rng(seed)
# well-spread points: greedy farthest-point from a large random pool (FS metric via |<z,w>|)
pool = rng.normal(size=(20 * N, 3)) + 1j * rng.normal(size=(20 * N, 3)); pool /= np.linalg.norm(pool, axis=1, keepdims=True)
sel = [0]; dmax = np.abs(pool @ pool[0].conj()) ** 2
for t in range(N - 1):
    i = int(np.argmin(dmax)); sel.append(i); dmax = np.maximum(dmax, np.abs(pool @ pool[i].conj()) ** 2)
Z = pool[sel]; cover = float(np.min(dmax))   # min over pool of max overlap with the net: covering quality
UU, VV = [], []
for i0 in range(0, N, 500):
    G = np.abs(Z[i0:i0 + 500] @ Z.conj().T) ** 2; ii, jj = np.nonzero(G < eps); m = jj > ii + i0; UU.append(ii[m] + i0); VV.append(jj[m])
U = np.concatenate(UU).astype(np.int32); V = np.concatenate(VV).astype(np.int32)
t0 = time.time(); st = None
for sd in range(1, 4):
    c, conf = colour_tabu(N, U, V, K, iters=300000 * sd, seed=sd)
    if conf == 0: st = 'SAT_tabu'; break
if st is None:
    fd, fn = tempfile.mkstemp(suffix='.cnf', dir=(_paths_tmp())); os.close(fd)
    with open(fn, 'w') as f:
        f.write('p cnf %d %d\n' % (K * N, N + K * len(U) + 1))
        base = (K * np.arange(N))[:, None] + np.arange(1, K + 1)[None, :]; np.savetxt(f, np.c_[base, np.zeros(N, np.int64)], fmt='%d')
        for c_ in range(K): np.savetxt(f, np.c_[-(K * U.astype(np.int64) + c_ + 1), -(K * V.astype(np.int64) + c_ + 1), np.zeros(len(U), np.int64)], fmt='%d')
        f.write('1 0\n')
    try: p = subprocess.run([(_paths_os.environ.get('KISSAT', _paths_which('kissat') or 'kissat')), '-q', fn], capture_output=True, text=True, timeout=TL); rc = p.returncode
    except subprocess.TimeoutExpired: rc = -1
    (os.path.exists(fn) and os.remove(fn)); st = {10: 'SAT', 20: 'UNSAT', -1: 'TIME'}.get(rc, 'ERR%d' % rc)
print(json.dumps({'N': N, 'eps': eps, 'K': K, 'edges': len(U), 'mean_deg': round(2 * len(U) / N, 1), 'net_cover_overlap': round(cover, 4), 'result': st, 'sec': round(time.time() - t0, 1)}), flush=True)
