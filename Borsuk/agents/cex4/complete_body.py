#!/usr/bin/env python3
"""cex4: near-complete crux bodies and their sampled beta_5.
Greedy completion: start from X0 (contacts first, diam <= 1, inside B(0, R), R^2 = 1/3); candidate pool = random points of
B(0, R); repeatedly add the pool point farthest from Y among those within distance 1 of all of Y (so diam Y <= 1 always),
until every remaining admissible pool point is within ETA of Y.  Y then approximates a complete (constant-width) body K with
the same circumball.  Then: far graph of Y at thresholds t (pairs >= t), 5-colourability by CaDiCaL.  UNSAT at t => every
completion K of Y has beta_5(K) >= t.  Usage: complete_body.py X0.npy NPOOL ETA SEED t1,t2,... OUTPREFIX [TL] [NSUB]"""
import sys, json, time, threading, numpy as np
from pysat.solvers import Cadical153
X0 = np.load(sys.argv[1]); NPOOL, ETA, seed = int(sys.argv[2]), float(sys.argv[3]), int(sys.argv[4])
ts = [float(x) for x in sys.argv[5].split(',')]; outp = sys.argv[6]; TL = float(sys.argv[7]) if len(sys.argv) > 7 else 1800
NSUB = int(sys.argv[8]) if len(sys.argv) > 8 else 0
rng = np.random.default_rng(seed); R = np.sqrt(1 / 3)
if NSUB and len(X0) > 3 + NSUB: X0 = np.vstack([X0[:3], X0[3:][rng.choice(len(X0) - 3, NSUB, replace=False)]])
d = rng.normal(size=(NPOOL, 4)); d /= np.linalg.norm(d, axis=1, keepdims=True)
C = d * (R * rng.uniform(0, 1, NPOOL) ** 0.25)[:, None]           # uniform in the ball
C = np.vstack([C, d[: NPOOL // 2] * R * (1 - 1e-12)])               # plus sphere points
t0 = time.time(); Y = [x for x in X0]
mx = np.zeros(len(C)); mn = np.full(len(C), np.inf)
for i0 in range(0, len(X0), 512):
    B = X0[i0:i0 + 512]; D = np.sqrt(((C[:, None, :] - B[None]) ** 2).sum(-1)); mx = np.maximum(mx, D.max(1)); mn = np.minimum(mn, D.min(1))
alive = mx <= 1.0
while True:
    idx = np.flatnonzero(alive)
    if len(idx) == 0: break
    k = idx[np.argmax(mn[idx])]
    if mn[k] < ETA: break
    z = C[k]; Y.append(z); dz = np.sqrt(((C - z) ** 2).sum(1)); mx = np.maximum(mx, dz); mn = np.minimum(mn, dz); alive &= mx <= 1.0
Y = np.array(Y); N = len(Y); nn = (Y * Y).sum(1); D2 = nn[:, None] + nn[None] - 2 * Y @ Y.T
info = {'N': N, 'added': N - len(X0), 'maxdist': float(np.sqrt(D2.max())), 'sec_completion': round(time.time() - t0, 1),
        'alive_left': int(alive.sum())}
print(json.dumps(info), flush=True); np.save(outp + '_Y.npy', Y)
iu = np.triu_indices(N, 1); dd = np.sqrt(np.maximum(D2[iu], 0)); del D2
for t in ts:
    m = dd >= t; U, V = iu[0][m], iu[1][m]; s = Cadical153(); v = lambda i, c: 5 * i + c + 1; t1 = time.time()
    for i in range(N): s.add_clause([v(i, c) for c in range(5)])
    for a, b in zip(U.tolist(), V.tolist()):
        for c in range(5): s.add_clause([-v(a, c), -v(b, c)])
    if len(U): s.add_clause([v(int(U[0]), 0)]); s.add_clause([v(int(V[0]), 1)])
    tm = threading.Timer(TL, lambda: s.interrupt()); tm.start(); res = s.solve_limited(expect_interrupt=True); tm.cancel()
    out = {'t': t, 'farE': int(m.sum()), 'result': {True: 'SAT', False: 'UNSAT', None: 'TIMEOUT'}[res], 'sec': round(time.time() - t1, 1)}
    if res:
        mm = set(l for l in s.get_model() if l > 0); col = np.array([next(c for c in range(5) if v(i, c) in mm) for i in range(N)])
        np.save(outp + '_col_%g.npy' % t, col)
    print(json.dumps(out), flush=True); s.delete()
