#!/usr/bin/env python3
"""D1 unions: X = O1 ∪ t·O2 for two orbits of one group (concentric, scale t chosen so that a cross squared distance equals an
intra one, exact in the field), every squared distance s that is the diameter of some subset; whole-pool 5-colouring of the
s-graph restricted to points within sqrt s of something (all of X).  Colourable => no subset of X with diameter^2 = s is a
counterexample.  Reports failures for the 2-level search.  Usage: d1_union.py GROUP MAXPTS ITERS OUT"""
import sys, json, itertools, numpy as np
from fractions import Fraction as Fr
sys.path.insert(0, 'Borsuk/code')
import d1
from tabu import colour_tabu
grp, MAXPTS, ITERS, out = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), sys.argv[4]
sets = [(nm, f, pts) for nm, f, pts, vt in d1.sets_for(grp) if len(pts) <= MAXPTS]
field = sets[0][1]; d1.set_field(field); wf = d1.WF[field]
def fl(P):
    X = np.array([[float(u.a) + float(u.b) * wf for u in q] for q in P]); return X - X.mean(0)   # centre (A4 orbits sit in shifted hyperplanes)
for (n1, _, P1), (n2, _, P2) in itertools.combinations_with_replacement(sets, 2):
    if n1 == n2: continue
    A = fl(P1); B = fl(P2); ra = float(np.linalg.norm(A[0])); rb = float(np.linalg.norm(B[0]))
    # rational scales t = p/q (q <= 3) with t*rb in [0.5 ra, 2 ra]
    for t in sorted({Fr(p, q) for q in (1, 2, 3) for p in range(1, 13) if 0.5 * ra <= float(Fr(p, q)) * rb <= 2 * ra}):
        X = np.vstack([A, float(t) * B]); n = len(X); G = X @ X.T; nr = np.diag(G); D = nr[:, None] + nr[None, :] - 2 * G
        # thresholds: values attained by cross pairs (else nothing new) that are >= the intra diameters' scale
        cross = np.round(D[:len(A), len(A):], 9); vals = np.unique(cross)
        for s in vals[-6:]:
            E = np.argwhere(np.triu(np.abs(D - s) < 1e-7, 1))
            if len(E) == 0: continue
            U, V = E[:, 0].astype(np.int32), E[:, 1].astype(np.int32); best = None
            for sd in range(1, 3):
                c, conf = colour_tabu(n, U, V, 5, iters=ITERS * sd, seed=sd)
                best = conf if best is None else min(best, conf)
                if conf == 0: break
            with open(out, 'a') as f: f.write(json.dumps({'O1': n1, 'O2': n2, 't': str(t), 's': round(float(s), 6), 'n': n, 'edges': int(len(U)), 'conf': int(best)}) + '\n')
