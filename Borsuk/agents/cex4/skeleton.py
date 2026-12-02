#!/usr/bin/env python3
"""cex4: singular skeleton of a near-complete crux body (crux Theorem SR: K splits iff the closure of its singular set does).
Y = greedy completion (complete_body.py style) of a seed X; for each point y of Y its partner directions are
U(y) = {(y - y')/|y - y'| : |y - y'| >= 1 - EPS}; y is 'singular' if U(y) spans angular radius >= THETA (normal cone not a point).
Test: band graph of the singular points (pairs at distance in [1 - EPSB, 1]) 5-colourable?  Usage:
skeleton.py SEED.npy NPOOL ETA SEED EPS THETA_DEG EPSB1,EPSB2,... OUT"""
import sys, json, time, numpy as np
from pysat.solvers import Cadical153
X0 = np.load(sys.argv[1]); NPOOL, ETA, seed = int(sys.argv[2]), float(sys.argv[3]), int(sys.argv[4])
EPS, TH = float(sys.argv[5]), float(sys.argv[6]); EB = [float(x) for x in sys.argv[7].split(',')]; outp = sys.argv[8]
rng = np.random.default_rng(seed); R = np.sqrt(1 / 3)
d = rng.normal(size=(NPOOL, 4)); d /= np.linalg.norm(d, axis=1, keepdims=True)
C = np.vstack([d * (R * rng.uniform(0, 1, NPOOL) ** 0.25)[:, None], d[: NPOOL // 2] * R * (1 - 1e-12)])
Y = [x for x in X0]; mx = np.zeros(len(C)); mn = np.full(len(C), np.inf)
for i0 in range(0, len(X0), 512):
    B = X0[i0:i0 + 512]; D = np.sqrt(((C[:, None, :] - B[None]) ** 2).sum(-1)); mx = np.maximum(mx, D.max(1)); mn = np.minimum(mn, D.min(1))
alive = mx <= 1.0
while True:
    idx = np.flatnonzero(alive)
    if len(idx) == 0: break
    k = idx[np.argmax(mn[idx])]
    if mn[k] < ETA: break
    z = C[k]; Y.append(z); dz = np.sqrt(((C - z) ** 2).sum(1)); mx = np.maximum(mx, dz); mn = np.minimum(mn, dz); alive &= mx <= 1.0
Y = np.array(Y); N = len(Y)
sing = []; spread = np.zeros(N)
for i0 in range(0, N, 1000):
    B = Y[i0:i0 + 1000]; D = np.sqrt(np.maximum((B * B).sum(1)[:, None] + (Y * Y).sum(1)[None] - 2 * B @ Y.T, 0))
    for a in range(len(B)):
        js = np.flatnonzero(D[a] >= 1 - EPS)
        if len(js) < 2: continue
        U = (B[a] - Y[js]) / D[a, js][:, None]; m = U.mean(0); m /= np.linalg.norm(m)
        spread[i0 + a] = np.degrees(np.arccos(np.clip(U @ m, -1, 1)).max())
S = np.flatnonzero(spread >= TH); Ys = Y[S]
print(json.dumps({'N': N, 'singular': len(S), 'spread_quantiles': np.round(np.quantile(spread, [0.5, 0.9, 0.99, 1]), 2).tolist()}), flush=True)
n = len(Ys); D = np.sqrt(np.maximum((Ys * Ys).sum(1)[:, None] + (Ys * Ys).sum(1)[None] - 2 * Ys @ Ys.T, 0)); iu = np.triu_indices(n, 1); dd = D[iu]
for eb in EB:
    m = (dd >= 1 - eb) & (dd <= 1 + 1e-9); U, V = iu[0][m], iu[1][m]; s = Cadical153(); v = lambda i, c: 5 * i + c + 1
    for i in range(n): s.add_clause([v(i, c) for c in range(5)])
    for a, b in zip(U.tolist(), V.tolist()):
        for c in range(5): s.add_clause([-v(a, c), -v(b, c)])
    print(json.dumps({'band_eps': eb, 'edges': int(m.sum()), 'result': 'SAT' if s.solve() else 'UNSAT'}), flush=True); s.delete()
np.save(outp + '_Y.npy', Y); np.save(outp + '_sing.npy', S)
