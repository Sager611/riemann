#!/usr/bin/env python3
"""farcegar.py (agent crux3): is the far graph G_t(Y) (pairs at distance >= t) of a GIVEN finite point set Y 5-colourable?
CEGAR: SAT (kissat) on a working subset, greedy extension to all of Y, add the failures.  UNSAT = a sub-set of Y whose far graph at t
is not 5-colourable (exact-able with cert4.py far).  Usage: farcegar.py Y.npy T1,T2,... OUTPREFIX [TL_sec]"""
import os as _paths_os
from shutil import which as _paths_which
import sys, os, json, time, subprocess, numpy as np
Y = np.load(sys.argv[1])[:, :4]; Ts = [float(t) for t in sys.argv[2].split(',')]; OUTP = sys.argv[3]
TL = float(sys.argv[4]) if len(sys.argv) > 4 else 7200; KIS = os.environ.get('KISSAT', (_paths_os.environ.get('KISSAT', _paths_which('kissat') or 'kissat')))
M = len(Y); rng = np.random.default_rng(5); nnY = (Y * Y).sum(1)
def far_edges(X, T):
    nn = (X * X).sum(1); D2 = nn[:, None] + nn[None] - 2 * X @ X.T; iu = np.triu_indices(len(X), 1); m = D2[iu] >= T * T
    return iu[0][m], iu[1][m]
def colour(n, U, V, tl, tag):
    cnf = '%s_%s.cnf' % (OUTP, tag); var = lambda a, c: 5 * int(a) + c + 1
    with open(cnf, 'w') as f:
        f.write('p cnf %d %d\n' % (5 * n, n + 5 * len(U) + (2 if len(U) else 0)))
        for a in range(n): f.write(' '.join(str(var(a, c)) for c in range(5)) + ' 0\n')
        for a, b in zip(U.tolist(), V.tolist()):
            for c in range(5): f.write('%d %d 0\n' % (-var(a, c), -var(b, c)))
        if len(U): f.write('%d 0\n%d 0\n' % (var(U[0], 0), var(V[0], 1)))
    p = subprocess.run([KIS, '-q', '--time=%d' % max(10, int(tl)), cnf], capture_output=True, text=True); os.remove(cnf)
    if p.returncode == 20: return 'UNSAT', None
    if p.returncode != 10: return 'TIME', None
    lits = set(int(t) for l in p.stdout.splitlines() if l.startswith('v') for t in l[1:].split() if int(t) > 0)
    return 'SAT', np.array([next(c for c in range(5) if var(a, c) in lits) for a in range(n)])
for T in Ts:
    t0 = time.time(); W = list(rng.choice(M, min(500, M), replace=False)); st = 'TIME'; rnd = 0
    while time.time() - t0 < TL:
        X = Y[W]; U, V = far_edges(X, T); rnd += 1
        st, col = colour(len(X), U, V, max(60, TL - (time.time() - t0)), 'T%s' % T)
        if st != 'SAT': break
        Wset = set(int(q) for q in W); Zarr = X.copy(); zarr = col.copy(); fail = []
        for i in rng.permutation(M):
            if int(i) in Wset: continue
            d2 = ((Zarr - Y[i]) ** 2).sum(1); bad = set(zarr[d2 >= T * T].tolist()); okc = [c for c in range(5) if c not in bad]
            if okc: Zarr = np.vstack([Zarr, Y[i]]); zarr = np.r_[zarr, okc[0]]
            else: fail.append(int(i))
        print(json.dumps({'T': T, 'round': rnd, 'n': len(W), 'fail': len(fail), 'sec': round(time.time() - t0)}), flush=True)
        if not fail: st = 'COL'; break
        W.extend(fail[:300])
    print(json.dumps({'Y': sys.argv[1], 'M': M, 'T': T, 'res': st, 'n': len(W)}), flush=True)
    if st == 'UNSAT': np.save('%s_unsat_%s.npy' % (OUTP, T), Y[W])
