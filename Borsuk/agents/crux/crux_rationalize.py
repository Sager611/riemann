#!/usr/bin/env python3
"""crux_rationalize.py - float points (npy) -> rational points strictly inside Omega_3^frame: scale by (1 - EPS) toward 0, round
to the grid 1/DEN.  Prints the minimum original far-pair distance kept (pairs >= THR) after the map.  Usage: IN.npy OUT.txt EPS DEN THR"""
import sys, numpy as np
from fractions import Fraction as Fr
X = np.load(sys.argv[1])[:, :4]; OUT = sys.argv[2]; EPS = float(sys.argv[3]); DEN = int(sys.argv[4]); THR = float(sys.argv[5])
Y = np.round(X * (1 - EPS) * DEN).astype(np.int64)
with open(OUT, 'w') as f:
    f.write('# %d points: round(x * (1 - %g) * %d) / %d; source %s\n' % (len(Y), EPS, DEN, DEN, sys.argv[1]))
    for y in Y: f.write(' '.join('%d/%d' % (int(v), DEN) for v in y) + '\n')
G = X @ X.T; nn = np.diag(G); D = np.sqrt(np.maximum(nn[:, None] + nn[None] - 2 * G, 0)); iu = np.triu_indices(len(X), 1)
Yf = Y / DEN; G2 = Yf @ Yf.T; n2 = np.diag(G2); D2 = np.sqrt(np.maximum(n2[:, None] + n2[None] - 2 * G2, 0))
far = D[iu] >= THR
print('points', len(Y), 'far pairs (orig >= THR)', int(far.sum()), 'min new distance of these %.9f' % D2[iu][far].min())
