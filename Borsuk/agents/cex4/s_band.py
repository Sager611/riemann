#!/usr/bin/env python3
"""cex4: 5-colourability of the BAND graph of S: edges for distances in [T, 1] (pairs > 1 never lie in a diameter-1 set,
so they may share a class).  K contacts first (their unit pairs are edges).  Usage: s_band.py S.npy K T1,T2,... TL"""
import sys, json, time, threading, numpy as np
from pysat.solvers import Cadical153
S = np.load(sys.argv[1]); K = int(sys.argv[2]); Ts = [float(x) for x in sys.argv[3].split(',')]; TL = float(sys.argv[4])
N = len(S); nn = (S * S).sum(1); D = np.sqrt(np.maximum(nn[:, None] + nn[None] - 2 * S @ S.T, 0)); iu = np.triu_indices(N, 1); d = D[iu]; del D
for T in Ts:
    band = (d >= T) & (d <= 1 + 1e-9)
    U, V = iu[0][band], iu[1][band]; s = Cadical153(); v = lambda i, c: 5 * i + c + 1; t0 = time.time()
    for i in range(N): s.add_clause([v(i, c) for c in range(5)])
    for a, b in zip(U.tolist(), V.tolist()):
        for c in range(5): s.add_clause([-v(a, c), -v(b, c)])
    tm = threading.Timer(TL, lambda: s.interrupt()); tm.start(); res = s.solve_limited(expect_interrupt=True); tm.cancel()
    print(json.dumps({'S': sys.argv[1].split('/')[-1], 'T': T, 'N': N, 'band_edges': int(band.sum()), 'far_edges': int((d >= T).sum()), 'result': {True: 'SAT', False: 'UNSAT', None: 'TIMEOUT'}[res], 'sec': round(time.time() - t0, 1)}), flush=True)
    s.delete()
