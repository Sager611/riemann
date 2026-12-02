#!/usr/bin/env python3
"""Structure of a sampled 5-colouring of Omega_5(P) at threshold thr (cex4 R5): per class, x4-range (x4 = normal of
the hyperplane of the 4 heavy contacts), nearest-contact counts, radius range.  Usage: r5_colstruct.py EDGES thr NRAY NSUP SEED"""
import sys, json, numpy as np
sys.path.insert(0, 'Borsuk/agents/cex4')
from r5lib import *
e = [float(x) for x in sys.argv[1].split(',')]; thr = float(sys.argv[2]); NRAY, NSUP, seed = int(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5])
rng = np.random.default_rng(seed); P, r = embed(e); S = sample(P, r, NRAY, NSUP, rng)
st, X, colz = cegar(S, thr, rng, TL=900)
print('status', st, 'r', r, 'n', len(S))
if colz is None: sys.exit()
Z, col = colz
# frame: normal of aff(p1..p4) (heavy contacts are indices 0,1,2 and the merged pair 3,4 -> use p0,p1,p2,(p3+p4)/2)
A = np.vstack([P[1] - P[0], P[2] - P[0], (P[3] + P[4]) / 2 - P[0]]); n = np.linalg.svd(A)[2][-1]
H = np.vstack([P[0], P[1], P[2], (P[3] + P[4]) / 2])
for c in range(5):
    Zc = Z[col == c]; t = Zc @ n; near = np.argmin(((Zc[:, None, :] - H[None]) ** 2).sum(-1), 1)
    d = np.sqrt(((Zc[:, None] - Zc[None]) ** 2).sum(-1)).max() if len(Zc) > 1 else 0
    print(json.dumps({'class': c, 'size': int(len(Zc)), 't_range': [round(float(t.min()), 3), round(float(t.max()), 3)], 'nearest_contact_counts': np.bincount(near, minlength=4).tolist(), 'diam': round(float(d), 4)}))
np.save('Borsuk/agents/cex4/out/r5_col_limit_%s.npy' % thr, np.c_[Z, col])
