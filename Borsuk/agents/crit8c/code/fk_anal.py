#!/usr/bin/env python3
"""Cluster analysis of an fk.py configuration (agent crit8c)."""
import numpy as np, sys
X = np.load(sys.argv[1]); n, d = X.shape
D2 = ((X[:, None, :] - X[None, :, :]) ** 2).sum(-1)
lab = -np.ones(n, int); c = 0
for i in range(n):
    if lab[i] < 0:
        lab[(D2[i] < 0.05) & (lab < 0)] = c; c += 1
print('clusters', c, 'sizes', list(np.bincount(lab)))
cent = np.array([X[lab == j].mean(0) for j in range(c)])
C2 = ((cent[:, None] - cent[None]) ** 2).sum(-1)
np.set_printoptions(precision=4, suppress=True, linewidth=200)
print('centroid sq dists')
print(C2)
for j in range(c):
    idx = np.where(lab == j)[0]
    if len(idx) != 3:
        print('cluster', j, 'pts', list(idx), 'internal sq dists')
        print(D2[np.ix_(idx, idx)])
print('max sq dist', D2.max())
