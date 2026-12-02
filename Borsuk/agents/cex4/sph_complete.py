#!/usr/bin/env python3
"""cex4: greedy SPHERICAL completion: from seed points (contacts first) add pool points of the circumsphere S(0, R) farthest from
the current set among those within distance 1 of all of it, until every admissible pool point is within ETA.  The result
approximates a spherical body of constant width 120 deg containing the contacts (all pairs <= 1).
Usage: sph_complete.py NPOOL ETA SEED OUT [SEED.npy]"""
import sys, numpy as np
NP, ETA, SEED, OUT = int(sys.argv[1]), float(sys.argv[2]), int(sys.argv[3]), sys.argv[4]
rng = np.random.default_rng(SEED); R = np.sqrt(1 / 3)
ang = np.radians([90, 210, 330]); CT = np.c_[R * np.cos(ang), R * np.sin(ang), np.zeros((3, 2))]
X0 = np.load(sys.argv[5]) if len(sys.argv) > 5 else CT
d = rng.normal(size=(NP, 4)); d /= np.linalg.norm(d, axis=1, keepdims=True); C = (d * R).astype(np.float64)
mx = np.zeros(len(C)); mn = np.full(len(C), np.inf)
for x in X0:
    dz = np.sqrt(((C - x) ** 2).sum(1)); mx = np.maximum(mx, dz); mn = np.minimum(mn, dz)
alive = mx <= 1.0; Y = [x for x in X0]
while True:
    idx = np.flatnonzero(alive)
    if len(idx) == 0: break
    k = idx[np.argmax(mn[idx])]
    if mn[k] < ETA: break
    z = C[k]; Y.append(z); dz = np.sqrt(((C - z) ** 2).sum(1)); mx = np.maximum(mx, dz); mn = np.minimum(mn, dz); alive &= mx <= 1.0
Y = np.array(Y); np.save(OUT, Y); n2 = (Y * Y).sum(1); D2 = n2[:, None] + n2[None] - 2 * Y @ Y.T
print('N', len(Y), 'max dist', np.sqrt(D2.max()))
