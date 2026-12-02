#!/usr/bin/env python3
"""crux_core.py - shrink a non-5-colourable far graph (points, threshold) by greedy chunked vertex deletion (CaDiCaL).
Keeps the induced far graph UNSAT; symmetry breaking by a greedy clique of the far graph.  Usage: crux_core.py IN.npy THR OUT.npy [TL_per_call]"""
import sys, time, threading, numpy as np
from pysat.solvers import Cadical153
X = np.load(sys.argv[1])[:, :4]; thr = float(sys.argv[2]); OUT = sys.argv[3]; TLC = float(sys.argv[4]) if len(sys.argv) > 4 else 300
rng = np.random.default_rng(0)
def edges(Y):
    G = Y @ Y.T; nn = np.diag(G); D2 = nn[:, None] + nn[None] - 2 * G
    iu = np.triu_indices(len(Y), 1); m = D2[iu] >= thr * thr
    return iu[0][m], iu[1][m]
def clique(n, U, V):
    adj = [set() for _ in range(n)]
    for a, b in zip(U, V): adj[a].add(b); adj[b].add(a)
    order = sorted(range(n), key=lambda v: -len(adj[v])); Q = []
    for v in order:
        if all(v in adj[q] for q in Q): Q.append(v)
        if len(Q) == 5: break
    return Q
def unsat(Y, tl):
    n = len(Y); U, V = edges(Y); s = Cadical153(); var = lambda a, c: int(a) * 5 + c + 1
    for a in range(n): s.add_clause([var(a, c) for c in range(5)])
    for a, b in zip(U, V):
        for c in range(5): s.add_clause([-var(a, c), -var(b, c)])
    for c, q in enumerate(clique(n, U, V)): s.add_clause([var(q, c)])
    t = threading.Timer(tl, lambda: s.interrupt()); t.start(); ok = s.solve_limited(expect_interrupt=True); t.cancel(); s.delete()
    return ok is False
assert unsat(X, 3600), 'input is not UNSAT (or timeout)'
keep = np.arange(len(X)); chunk = max(1, len(X) // 10); t0 = time.time()
while chunk >= 1:
    improved = False
    perm = rng.permutation(len(keep))
    for s0 in range(0, len(keep), chunk):
        drop = set(perm[s0:s0 + chunk].tolist())
        cand = np.array([k for i, k in enumerate(keep) if i not in drop])
        if len(cand) < 6: continue
        if unsat(X[cand], TLC):
            keep = cand; improved = True
            print('kept', len(keep), 'chunk', chunk, 'time %.0f' % (time.time() - t0), flush=True)
            np.save(OUT, X[keep]); break
    if not improved: chunk //= 2
np.save(OUT, X[keep]); print('final', len(keep))
