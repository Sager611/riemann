"""Append the boxes with some lambda > 1/4 to the band-B/C box lists (agent dr5).  Below 3/8, (V2) gives only lam_a <= 1 - 2r, and
1 - 2 r_lo > 1/4, so the first 2,088 boxes (built with LMAX = 1/4) miss these configurations.  Old indices are kept; extra boxes follow.
Coverage: let lam be sorted, sum 1, lam in [LMIN, LMAX_X].  If lam_0..lam_3 <= 1/4, their grid cells are old cells and lam lies in the old box
when lam_4 <= 1/4, else in the extra box of that tuple with lam_4 in [max(lo4, 1/4), min(1 - sum lo, LMAX_X)].  If some lam_j > 1/4 (j <= 3),
its cell is [1/4, LMAX_X] (new) and the full new box of that tuple is an extra box.  Usage: mk_extra_boxes.py BAND"""
import sys, pickle, math, numpy as np
from fractions import Fraction as Fr
BAND = sys.argv[1]; D = 'Borsuk/agents/dr5/out/'
LMIN = Fr(2, 27)
RLO = {'B': Fr(50351, 135868) + Fr(1, 256), 'C': Fr(3727, 10000)}[BAND]; LMAX_X = 1 - 2 * RLO; Q = Fr(1, 4); w = Fr(1, 128)
P = pickle.load(open(D + 'boxes_exact_128_%s.pkl' % BAND, 'rb')); X = np.load(D + 'boxes_w7_%s.npy' % BAND)
assert len(P) == len(X) == 2088 and max(max(h) for l, h in P) == Q, 'box list already extended or unexpected'
grid = [w * k for k in range(math.floor(LMIN / w), math.ceil(LMAX_X / w) + 1)]
extra = []; nfull = 0
for l0 in grid:
    for l1 in [g for g in grid if g >= l0]:
        for l2 in [g for g in grid if g >= l1]:
            for l3 in [g for g in grid if g >= l2]:
                lo = [max(l, LMIN) for l in (l0, l1, l2, l3)]; hi = [min(l + w, LMAX_X) for l in (l0, l1, l2, l3)]
                if any(lo[a] > hi[a] for a in range(4)): continue
                lo4 = max(1 - sum(hi), lo[3], LMIN); hi4 = min(1 - sum(lo), LMAX_X)
                if lo4 > hi4: continue
                if any(hi[a] > Q for a in range(4)):
                    extra.append((lo + [lo4], hi + [hi4])); nfull += 1
                elif hi4 > Q:
                    a4 = max(lo4, Q)
                    if a4 <= hi4: extra.append((lo + [a4], hi + [hi4]))
P2 = P + extra; X2 = np.vstack([X, np.array([[float(v) for v in l] + [float(v) for v in h] for l, h in extra])])
pickle.dump(P2, open(D + 'boxes_exact_128_%s.pkl' % BAND, 'wb')); np.save(D + 'boxes_w7_%s.npy' % BAND, X2)
print(BAND, 'LMAX_X', LMAX_X, float(LMAX_X), 'extra boxes', len(extra), '(full new-cell boxes %d)' % nfull, 'total', len(P2))
