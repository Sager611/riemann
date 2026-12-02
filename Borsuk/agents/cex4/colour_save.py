#!/usr/bin/env python3
"""cex4: save one 5-colouring of the far graph of S at threshold t (K contacts first; contact pairs at 1 +- 1e-9 are far).
Usage: colour_save.py S.npy K t OUT_col.npy [TL]"""
import sys, json, time, threading, numpy as np
from pysat.solvers import Cadical153
S = np.load(sys.argv[1]); K = int(sys.argv[2]); t = float(sys.argv[3]); out = sys.argv[4]; TL = float(sys.argv[5]) if len(sys.argv) > 5 else 3600
N = len(S); nn = (S * S).sum(1); D = np.sqrt(np.maximum(nn[:, None] + nn[None] - 2 * S @ S.T, 0)); iu = np.triu_indices(N, 1)
far = D[iu] >= t
if t <= 1 + 1e-12: far |= (D[iu] >= 1 - 1e-9) & (iu[0] < K) & (iu[1] < K)
U, V = iu[0][far], iu[1][far]; s = Cadical153(); v = lambda i, c: 5 * i + c + 1
for i in range(N): s.add_clause([v(i, c) for c in range(5)])
for a, b in zip(U.tolist(), V.tolist()):
    for c in range(5): s.add_clause([-v(a, c), -v(b, c)])
s.add_clause([v(0, 0)]); s.add_clause([v(1, 1)]) if far[0] else None
tm = threading.Timer(TL, lambda: s.interrupt()); tm.start(); res = s.solve_limited(expect_interrupt=True); tm.cancel()
if res:
    m = set(l for l in s.get_model() if l > 0); col = np.array([next(c for c in range(5) if v(i, c) in m) for i in range(N)]); np.save(out, col)
print(json.dumps({'t': t, 'N': N, 'farE': int(far.sum()), 'result': {True: 'SAT', False: 'UNSAT', None: 'TIMEOUT'}[res]}))
