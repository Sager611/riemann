#!/usr/bin/env python3
"""Largest eps for which the eps-orthogonality graph on an N-point well-spread net of CP^2 (or RP^{k-1}) is K-colourable
(tabu; kissat 120 s on failure).  A closed K-cover of the projective space without orthogonal pairs has margin eps0 <= this
value for every net: eps_max(N) -> 0 as N grows is evidence of a topological obstruction.  Usage: proj_epsmax.py SEED FIELD k N K"""
import os as _paths_os
from tempfile import gettempdir as _paths_tmp
from shutil import which as _paths_which
import numpy as np, sys, json, os, subprocess, tempfile, time
sys.path.insert(0, 'Borsuk/code')
from tabu import colour_tabu
seed, field, k, N, K = int(sys.argv[1]), sys.argv[2], int(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5])
LO, HI, KTL = (float(sys.argv[6]), float(sys.argv[7]), int(sys.argv[8])) if len(sys.argv) > 8 else (0.0, 0.5, 120)
rng = np.random.default_rng(seed); cplx = field == 'C'
pool = rng.normal(size=(20 * N, k)) + (1j * rng.normal(size=(20 * N, k)) if cplx else 0); pool /= np.linalg.norm(pool, axis=1, keepdims=True)
sel = [0]; dmax = np.abs(pool @ pool[0].conj()) ** 2
for t in range(N - 1):
    i = int(np.argmin(dmax)); sel.append(i); dmax = np.maximum(dmax, np.abs(pool @ pool[i].conj()) ** 2)
Z = pool[sel]; cover = float(np.min(dmax))
G = np.abs(Z @ Z.conj().T) ** 2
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
    try: p = subprocess.run([(_paths_os.environ.get('KISSAT', _paths_which('kissat') or 'kissat')), '-q', fn], capture_output=True, text=True, timeout=KTL); rc = p.returncode
    except subprocess.TimeoutExpired: rc = -1
    (os.path.exists(fn) and os.remove(fn))
    return (rc == 10) if rc != 20 else False, (len(U), {10: 'SAT', 20: 'UNSAT', -1: 'TIME'}.get(rc, 'ERR'))
lo, hi = LO, HI; hist = []
for it in range(7):
    mid = (lo + hi) / 2; ok, ne = colourable(mid); hist.append((round(mid, 4), ok, ne))
    if ok: lo = mid
    else: hi = mid
print(json.dumps({'field': field, 'k': k, 'N': N, 'K': K, 'cover_overlap': round(cover, 4), 'eps_max_in': [round(lo, 4), round(hi, 4)], 'hist': hist}), flush=True)
