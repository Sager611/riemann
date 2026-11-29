#!/usr/bin/env python3
"""D2 in R^n (n = 5..8): lattice subsets of squared diameter s by whole-pool colouring with K = n + 1 colours.
Lattices (integer coordinates): Z<n>, D<n> (even coordinate sum), E8 (scaled by 2: all coordinates even or all odd,
sum = 0 mod 4; squared distances 4x the standard ones).  Pool = L ∩ B(0, sqrt s), graph = pairs at squared distance
exactly s.  Usage: d2n_whole.py LATTICE SMIN SMAX ITERS"""
import sys, json, itertools, numpy as np
sys.path.insert(0, 'Borsuk/code')
from tabu import colour_tabu
lat, SMIN, SMAX, ITERS = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4])
n = 8 if lat == 'E8' else int(lat[1:]); K = n + 1
def member(v):
    if lat[0] == 'Z': return True
    if lat[0] == 'D': return sum(v) % 2 == 0
    return (all(x % 2 == 0 for x in v) or all(x % 2 for x in v)) and sum(v) % 4 == 0
cache = {}
def pool(s):
    R = int(np.floor(np.sqrt(s)))
    pts = [v for v in itertools.product(range(-R, R + 1), repeat=n) if sum(x * x for x in v) <= s and member(v)]
    return np.array(pts, np.int64)
for s in range(SMIN, SMAX + 1):
    P = pool(s); m = len(P); nr = (P * P).sum(1); II, JJ = [], []
    for a in range(0, m, 512):
        D = nr[a:a + 512, None] + nr[None, :] - 2 * (P[a:a + 512] @ P.T); i_, j_ = np.nonzero(D == s); k_ = j_ > i_ + a; II.append(i_[k_] + a); JJ.append(j_[k_])
    U = np.concatenate(II).astype(np.int32); V = np.concatenate(JJ).astype(np.int32)
    if len(U) == 0: continue
    best = None
    for sd in range(1, 4):
        c, conf = colour_tabu(m, U, V, K, iters=ITERS * sd, seed=sd)
        best = conf if best is None else min(best, conf)
        if conf == 0: assert not np.any(c[U] == c[V]); break
    print(json.dumps({'lattice': lat, 'K': K, 's': s, 'n': m, 'edges': int(len(U)), 'conf': int(best)}), flush=True)
