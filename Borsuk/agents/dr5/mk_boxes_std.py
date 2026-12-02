"""Standard sorted lambda-box enumeration (grid 1/128) for a band below 3/8, with LMAX = 1 - 2 r_lo exactly (agent dr5).
Same enumeration as cover_check.boxes_exact and ref_check.py (tuples k0 <= k1 <= k2 <= k3, lambda_4 derived).  Usage: DR5_BAND=B mk_boxes_std.py"""
import sys, os, math, pickle
from fractions import Fraction as Fr
sys.path.insert(0, 'Borsuk/agents/dr5')
import cover_check3 as cc
w = Fr(1, 128); LMIN, LMAX = cc.LMIN, cc.LMAX; out = []
grid = [w * k for k in range(math.floor(LMIN / w), math.ceil(LMAX / w) + 1)]
for l0 in grid:
    for l1 in [g for g in grid if g >= l0]:
        for l2 in [g for g in grid if g >= l1]:
            for l3 in [g for g in grid if g >= l2]:
                lo = [max(l, LMIN) for l in (l0, l1, l2, l3)]; hi = [min(l + w, LMAX) for l in (l0, l1, l2, l3)]
                if any(lo[a] > hi[a] for a in range(4)): continue
                lo4 = max(1 - sum(hi), lo[3], LMIN); hi4 = min(1 - sum(lo), LMAX)
                if lo4 > hi4: continue
                out.append((lo + [lo4], hi + [hi4]))
P = 'Borsuk/agents/dr5/out/boxes_exact_128_%sstd.pkl' % cc.BAND; pickle.dump(out, open(P, 'wb'))
print(cc.BAND, 'LMIN', LMIN, 'LMAX', LMAX, float(LMAX), 'boxes', len(out), '->', P)
