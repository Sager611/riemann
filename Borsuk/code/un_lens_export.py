#!/usr/bin/env python3
"""Export one un_bnb lens: un_lens_export.py KIND v1 v2 p q s x0 y OUT.npy -> prints forced indices 'i0,iy'."""
import sys, itertools, numpy as np
kind = sys.argv[1]; v1 = tuple(int(x) for x in sys.argv[2].split(',')); v2 = tuple(int(x) for x in sys.argv[3].split(','))
p, q, s, x0, y = (int(x) for x in sys.argv[4:9]); out = sys.argv[9]; n = len(v1)
src = open('Borsuk/code/un_bnb.py').read(); i = src.index('def orbit'); lines = src[i:].split(chr(10)); keep = [lines[0]]
for l in lines[1:]:
    if l.startswith(' ') or not l.strip(): keep.append(l)
    else: break
ns = {'np': np, 'itertools': itertools, 'kind': kind, 'n': n}; exec(chr(10).join(keep), ns)
X = np.vstack([q * ns['orbit'](v1), p * ns['orbit'](v2)]).astype(np.int64)
d0 = ((X - X[x0]) ** 2).sum(1); dy = ((X - X[y]) ** 2).sum(1); assert d0[y] == s
L = np.flatnonzero((d0 <= s) & (dy <= s)).tolist(); np.save(out, X[L].astype(float)); print('%d,%d' % (L.index(x0), L.index(y)), len(L))
