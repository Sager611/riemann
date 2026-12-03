#!/usr/bin/env python3
"""Evaluate the fk2.py penalty of saved configurations. Usage: fk_eval.py k SEP FILE.npy [FILE2.npy ...]"""
import sys, itertools, numpy as np
k, SEP = int(sys.argv[1]), float(sys.argv[2])
for fn in sys.argv[3:]:
    X = np.load(fn); n, d = X.shape
    iu, ju = np.triu_indices(n, 1); P = len(iu)
    pid = np.zeros((n, n), np.int32); pid[iu, ju] = np.arange(P); pid[ju, iu] = np.arange(P)
    Q = np.array(list(itertools.combinations(range(n), k + 1)), dtype=np.int32)
    PQ = np.stack([pid[Q[:, a], Q[:, b]] for a, b in itertools.combinations(range(k + 1), 2)], 1)
    D = X[iu] - X[ju]; s = np.einsum('ij,ij->i', D, D)
    over = np.maximum(s - 1, 0); r = np.maximum(1 - s[PQ].max(1), 0)
    val = over @ over + r @ r
    if SEP > 0:
        w = np.maximum(SEP * SEP - s, 0); val += w @ w
    print(fn.split('/')[-1], n, d, 'penalty %.12f' % val, 'max_s %.6f' % s.max(), 'min_s %.2e' % s.min(), 'pairs s<0.01: %d' % int((s < 0.01).sum()))
