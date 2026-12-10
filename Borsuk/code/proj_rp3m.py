#!/usr/bin/env python3
"""eps_max for the external projector set of RP^3 projected along a unit traceless symmetric M to R^8:
projected distance^2 = 2 - 2(u.v)^2 - (u'Mu - v'Mv)^2, diameter sqrt 2 at u perp v with u'Mu = v'Mv.
Graph {2(u.v)^2 + (m_u - m_v)^2 < eps} on a greedy N-net of RP^3; largest eps with a K-colouring (tabu; kissat KTL s,
TIME counts as failure).  eps_max(N) -> 0 suggests no K-part Borsuk partition.  Usage: proj_rp3m.py SEED MTYPE N K LO HI KTL"""
import os as _paths_os
from tempfile import gettempdir as _paths_tmp
from shutil import which as _paths_which
import numpy as np, sys, json, os, subprocess, tempfile
sys.path.insert(0, 'Borsuk/code')
from tabu import colour_tabu
seed, mt, N, K, LO, HI, KTL = int(sys.argv[1]), sys.argv[2], int(sys.argv[3]), int(sys.argv[4]), float(sys.argv[5]), float(sys.argv[6]), int(sys.argv[7])
rng = np.random.default_rng(seed)
M = {'a': np.diag([3., -1, -1, -1]), 'b': np.diag([1., 1, -1, -1]), 'none': np.zeros((4, 4))}.get(mt)
if M is None:
    A = np.random.default_rng(99).normal(size=(4, 4)); M = A + A.T; M -= np.trace(M) / 4 * np.eye(4)
if np.linalg.norm(M) > 0: M = M / np.linalg.norm(M)
pool = rng.normal(size=(20 * N, 4)); pool /= np.linalg.norm(pool, axis=1, keepdims=True)
sel = [0]; dmax = np.abs(pool @ pool[0])
for t in range(N - 1):
    i = int(np.argmin(dmax)); sel.append(i); dmax = np.maximum(dmax, np.abs(pool @ pool[i]))
Z = pool[sel]; m = np.einsum('ij,jk,ik->i', Z, M, Z)
G = 2 * (Z @ Z.T) ** 2 + (m[:, None] - m[None, :]) ** 2
def colourable(eps):
    ii, jj = np.nonzero(np.triu(G < eps, 1)); U = ii.astype(np.int32); V = jj.astype(np.int32)
    for sd in range(1, 4):
        c, conf = colour_tabu(N, U, V, K, iters=400000 * sd, seed=sd)
        if conf == 0: return True, (len(U), 'tabu')
    fd, fn = tempfile.mkstemp(suffix='.cnf', dir=(_paths_tmp())); os.close(fd)
    with open(fn, 'w') as f:
        f.write('p cnf %d %d\n' % (K * N, N + K * len(U) + 1))
        base = (K * np.arange(N))[:, None] + np.arange(1, K + 1)[None, :]; np.savetxt(f, np.c_[base, np.zeros(N, np.int64)], fmt='%d')
        for c_ in range(K): np.savetxt(f, np.c_[-(K * U.astype(np.int64) + c_ + 1), -(K * V.astype(np.int64) + c_ + 1), np.zeros(len(U), np.int64)], fmt='%d')
        f.write('1 0\n')
    try: rc = subprocess.run([(_paths_os.environ.get('KISSAT', _paths_which('kissat') or 'kissat')), '-q', fn], capture_output=True, text=True, timeout=KTL).returncode
    except subprocess.TimeoutExpired: rc = -1
    (os.path.exists(fn) and os.remove(fn))
    return rc == 10, (len(U), {10: 'SAT', 20: 'UNSAT', -1: 'TIME'}.get(rc, 'ERR'))
lo, hi = LO, HI; hist = []
for it in range(6):
    mid = (lo + hi) / 2; ok, ne = colourable(mid); hist.append((round(mid, 4), ok, ne))
    if ok: lo = mid
    else: hi = mid
print(json.dumps({'M': mt, 'N': N, 'K': K, 'eps_max_in': [round(lo, 4), round(hi, 4)], 'hist': hist}), flush=True)
