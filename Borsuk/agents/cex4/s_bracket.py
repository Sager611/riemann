#!/usr/bin/env python3
"""cex4: 5-colourability of the far graph of a fixed point set S at several thresholds t (pairs at distance >= t).
UNSAT at t => beta_5(any body containing S) >= t (certify with t3_cert.py / r5_cert.py).  K contacts first: pairs among
them at distance 1 +- 1e-9 count as far for t <= 1.  Usage: s_bracket.py S.npy K t1,t2,... TL_seconds"""
import sys, json, time, threading, numpy as np
from pysat.solvers import Cadical153
S = np.load(sys.argv[1]); K = int(sys.argv[2]); ts = [float(x) for x in sys.argv[3].split(',')]; TL = float(sys.argv[4])
N = len(S); nn = (S * S).sum(1); D = np.sqrt(np.maximum(nn[:, None] + nn[None] - 2 * S @ S.T, 0)); iu = np.triu_indices(N, 1)
for t in ts:
    far = D[iu] >= t
    if t <= 1 + 1e-12: far |= (D[iu] >= 1 - 1e-9) & (iu[0] < K) & (iu[1] < K)
    U, V = iu[0][far], iu[1][far]; s = Cadical153(); v = lambda i, c: 5 * i + c + 1; t0 = time.time()
    for i in range(N): s.add_clause([v(i, c) for c in range(5)])
    for a, b in zip(U.tolist(), V.tolist()):
        for c in range(5): s.add_clause([-v(a, c), -v(b, c)])
    s.add_clause([v(int(U[0]), 0)]); s.add_clause([v(int(V[0]), 1)])
    tm = threading.Timer(TL, lambda: s.interrupt()); tm.start(); res = s.solve_limited(expect_interrupt=True); tm.cancel()
    print(json.dumps({'S': sys.argv[1], 't': t, 'N': N, 'farE': int(far.sum()), 'result': {True: 'SAT', False: 'UNSAT', None: 'TIMEOUT'}[res], 'sec': round(time.time() - t0, 1)}), flush=True)
    s.delete()
