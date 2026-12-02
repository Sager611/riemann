#!/usr/bin/env python3
"""cex4: exact unit-distance graph of the lattice points (1/k)Z^4 inside the crux body
    Omega_3 = B(0, sqrt(1/3)) cap_i B(p_i, 1),  p_1 = (-1/2,-1/6,-1/6,-1/6), p_2 = (1/2,-1/6,-1/6,-1/6), p_3 = (0,1/3,1/3,1/3)
(k a multiple of 6, so the contacts are lattice points).  Edges: pairs at distance exactly 1 (integer arithmetic).
UNSAT (not 5-colourable) => every partition of Omega_3 into 5 parts has a part containing a unit pair x, y, and T + {x, y} is a
diameter-1 set with circumradius^2 1/3 and contacts T: every contacts-only rule at the crux fails (exact).
Usage: lattice_unit.py k [TL] [OUTPREFIX]"""
import sys, json, time, threading, itertools, numpy as np
from pysat.solvers import Cadical153
k = int(sys.argv[1]); TL = float(sys.argv[2]) if len(sys.argv) > 2 else 3600; outp = sys.argv[3] if len(sys.argv) > 3 else None
assert k % 6 == 0
P = np.array([[-3, -1, -1, -1], [3, -1, -1, -1], [0, 2, 2, 2]], np.int64) * (k // 6)   # contacts in units of 1/k
K2 = k * k; R2 = K2 // 3                                                               # |x|^2 <= k^2/3 (k^2 divisible by 3)
m = int(np.floor(np.sqrt(R2))) + 1; g = np.arange(-m, m + 1)
X = np.array(np.meshgrid(g, g, g, g, indexing='ij')).reshape(4, -1).T
ok = ((X * X).sum(1) <= R2)
for p in P: ok &= (((X - p) ** 2).sum(1) <= K2)
X = X[ok]; N = len(X)
B = 4 * m + 4; code = lambda Z: (((Z[:, 0] + 2 * m) * B + Z[:, 1] + 2 * m) * B + Z[:, 2] + 2 * m) * B + Z[:, 3] + 2 * m
cx = code(X); order = np.argsort(cx); cs = cx[order]
idx = {tuple(x): i for i, x in enumerate(X.tolist())}
assert all(tuple(p) in idx for p in P.tolist())
# unit vectors: integer v with |v|^2 = k^2
b = np.arange(-k, k + 1); V = np.array(np.meshgrid(b, b, b, b, indexing='ij')).reshape(4, -1).T; V = V[(V * V).sum(1) == K2]
EI, EJ = [], []
for v in V:
    if tuple(v) <= (0, 0, 0, 0): continue                                             # each unordered pair once (v vs -v)
    Y = X + v; inb = (np.abs(Y) <= 2 * m).all(1); cy = code(np.where(inb[:, None], Y, 0))
    pos = np.searchsorted(cs, cy); pos[pos >= N] = 0; hit = inb & (cs[pos] == cy)
    EI.append(np.flatnonzero(hit)); EJ.append(order[pos[hit]])
EI = np.concatenate(EI); EJ = np.concatenate(EJ); E = list(zip(np.minimum(EI, EJ).tolist(), np.maximum(EI, EJ).tolist()))
deg = np.bincount(np.r_[EI, EJ], minlength=N)
print(json.dumps({'k': k, 'N': N, 'unit_vectors': len(V), 'E': len(E), 'max_deg': int(deg.max()), 'isolated': int((deg == 0).sum())}), flush=True)
s = Cadical153(); var = lambda i, c: 5 * i + c + 1
for i in range(N): s.add_clause([var(i, c) for c in range(5)])
for i, j in E:
    for c in range(5): s.add_clause([-var(i, c), -var(j, c)])
ci = [idx[tuple(p)] for p in P.tolist()]
for c, i in enumerate(ci): s.add_clause([var(i, c)])                                  # contacts: colours 0, 1, 2 (they form a unit triangle)
t0 = time.time(); tm = threading.Timer(TL, lambda: s.interrupt()); tm.start(); res = s.solve_limited(expect_interrupt=True); tm.cancel()
out = {'k': k, 'N': N, 'E': len(E), 'result': {True: 'SAT', False: 'UNSAT', None: 'TIMEOUT'}[res], 'sec': round(time.time() - t0, 1)}
print(json.dumps(out), flush=True)
if outp:
    np.save(outp + '_X.npy', X); np.save(outp + '_E.npy', np.array(E))
    if res: m_ = set(l for l in s.get_model() if l > 0); np.save(outp + '_col.npy', np.array([next(c for c in range(5) if var(i, c) in m_) for i in range(N)]))
