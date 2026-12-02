#!/usr/bin/env python3
"""efree38.py (agent ub38): X-free union bound on half-bodies. Omega = B(0,R) cap B(p_a,1) (four contacts) cap {y_4 >= -beta}.
E_free = E_Q #{cells k : diam(C_k(Q) cap Omega) >= 1}, estimated from dense boundary samples (radial function from an interior
point plus the flat face y_4 = -beta): a LOWER estimate of each diameter, hence of E_free.
Usage: efree38.py MODE r beta NB NROT"""
import sys, numpy as np
sys.path.insert(0, __file__.rsplit('/', 1)[0])
from anat38 import haar, V5
from geo38 import reg_tet, short_vertex
mode, r, beta, NB, NROT = sys.argv[1], float(sys.argv[2]), float(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5])
P = reg_tet(r) if mode == 'reg' else short_vertex(r); R = np.sqrt(r)
rng = np.random.default_rng(4)
def inside(Y):
    ok = ((Y ** 2).sum(1) <= r + 1e-12) & (Y[:, 3] >= -beta - 1e-12)
    for p in P: ok &= ((Y - p) ** 2).sum(1) <= 1 + 1e-12
    return ok
# boundary points: bisection along rays from c0 = (0,0,0,h) (interior)
c0 = np.array([0, 0, 0, 0.05]); assert inside(c0[None])[0]
d = rng.normal(size=(NB, 4)); d /= np.linalg.norm(d, axis=1, keepdims=True)
lo = np.zeros(NB); hi = np.full(NB, 2.0)
for _ in range(50):
    mid = (lo + hi) / 2; ok = inside(c0 + mid[:, None] * d); lo = np.where(ok, mid, lo); hi = np.where(ok, hi, mid)
S = c0 + lo[:, None] * d
S = np.vstack([S, P])
# keep only shell points (both ends of a unit chord in a cell have radius >= 0.49 at these r)
S = S[np.linalg.norm(S, axis=1) >= 0.45]
cnt = np.zeros(NROT); dm_all = []
Qs = haar(NROT, rng)
for n in range(NROT):
    A = V5 @ Qs[n].T  # rows: rotated axes (5,4)
    cl = np.argmax(S @ A.T, 1); c = 0
    for k in range(5):
        Y = S[cl == k]
        if len(Y) < 2: continue
        nY = (Y ** 2).sum(1); D2 = nY[:, None] + nY[None] - 2 * Y @ Y.T
        if D2.max() >= 1 - 1e-9: c += 1
    cnt[n] = c
print('mode %s r %.4f beta %.3f: boundary samples %d, E_free (lower est.) = %.3f, P(no cell >= 1) = %.3f' % (mode, r, beta, len(S), cnt.mean(), (cnt == 0).mean()))

