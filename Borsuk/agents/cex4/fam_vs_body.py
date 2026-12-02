#!/usr/bin/env python3
"""cex4: evaluate a family of central simplex fans (rotations Q_m) on a body sample Y (admissible, contacts first):
per fan the max cell diameter (only pairs at angle > 90 deg can exceed sqrt(2/3)); report the best fan of the family.
Usage: fam_vs_body.py FAMILY.npy BODY.npy [T]"""
import sys, numpy as np
F = np.load(sys.argv[1]); Y = np.load(sys.argv[2]); T = float(sys.argv[3]) if len(sys.argv) > 3 else 0.99
s5_ = np.sqrt(5); V5 = np.vstack([s5_ / 2 * np.eye(4) + (1 - s5_) / 8, -0.5 * np.ones((1, 4))])   # closed-form regular simplex (machine independent)
nn = (Y * Y).sum(1); keep = nn >= (max(T - np.sqrt(1 / 3), 0)) ** 2; Z = Y[keep]; zn = nn[keep]
def cell_diam(I):
    A = Z[I]; a = zn[I]; best = 0.0
    for s in range(0, len(A), 1500):
        d2 = a[s:s + 1500, None] + a[None] - 2 * A[s:s + 1500] @ A.T; best = max(best, d2.max())
    return np.sqrt(max(best, 0))
vals = []
for Q in F:
    Uq = Q if Q.shape == (5, 4) else V5 @ Q.T
    cl = np.argmax(Z @ Uq.T, 1); vals.append(max(cell_diam(np.flatnonzero(cl == k)) for k in range(5)))
vals = np.array(vals)
print('%s: N=%d (used %d) best fan of family %.4f  #fans < T=%.2f: %d / %d' % (sys.argv[2].split('/')[-1], len(Y), len(Z), vals.min(), T, (vals < T).sum(), len(F)))
