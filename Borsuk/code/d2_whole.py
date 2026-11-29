#!/usr/bin/env python3
"""D2 by whole-pool colouring: for a lattice L and a squared distance s, every subset of L with diameter^2 = s is (after a
translation) inside P = L ∩ B(0, sqrt s); if the graph on P joining pairs at squared distance exactly s is 5-colourable,
no such subset is a counterexample.  Lattices: Z4, D4 (even coordinate sum), A4 (Z^5, sum 0), A4s (A4* scaled by 5:
x in Z^5, sum 0, all coordinates congruent mod 5).  Usage: d2_whole.py LATTICE SMIN SMAX ITERS"""
import sys, json, itertools, numpy as np
sys.path.insert(0, 'Borsuk/code')
from tabu import colour_tabu
lat, SMIN, SMAX, ITERS = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4])
def pool(s):
    R = int(np.floor(np.sqrt(s))) + 1
    if lat in ('Z4', 'D4'):
        P = np.array([v for v in itertools.product(range(-R, R + 1), repeat=4) if sum(x * x for x in v) <= s and (lat == 'Z4' or sum(v) % 2 == 0)], np.int64)
    else:
        P = []
        for v in itertools.product(range(-R, R + 1), repeat=4):
            w = (*v, -sum(v))
            if lat == 'A4s' and len({x % 5 for x in w}) != 1: continue
            if sum(x * x for x in w) <= s: P.append(w)
        P = np.array(P, np.int64)
    return P
for s in range(SMIN, SMAX + 1):
    P = pool(s); n = len(P); nr = (P * P).sum(1); II, JJ = [], []
    for a in range(0, n, 512):
        D = nr[a:a + 512, None] + nr[None, :] - 2 * (P[a:a + 512] @ P.T); i_, j_ = np.nonzero(D == s); m = j_ > i_ + a; II.append(i_[m] + a); JJ.append(j_[m])
    ii, jj = np.concatenate(II), np.concatenate(JJ)
    if len(ii) == 0: continue
    U, V = ii.astype(np.int32), jj.astype(np.int32); best = None
    for sd in range(1, 4):
        c, conf = colour_tabu(n, U, V, 5, iters=ITERS * sd, seed=sd, init=None)
        best = conf if best is None else min(best, conf)
        if conf == 0: assert not np.any(c[U] == c[V]); break
    print(json.dumps({'lattice': lat, 's': s, 'n': n, 'edges': int(len(U)), 'conf': int(best)}), flush=True)
