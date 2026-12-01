#!/usr/bin/env python3
"""Soundness test for un_bnb.py: X is G-invariant, the two representatives meet every G-orbit of X, and equal canon(x0, y)
implies y, y' in one Stab_G(x0)-orbit (G = B_n or D_n, all elements enumerated).  Usage: un_stab_test.py KIND v1 v2 p q"""
import sys, os, itertools, numpy as np
src = open(os.environ.get('UNSRC', 'Borsuk/code/un_bnb.py')).read()
kind, a1, a2, p, q = sys.argv[1], sys.argv[2], sys.argv[3], int(sys.argv[4]), int(sys.argv[5])
v1 = tuple(int(x) for x in a1.split(',')); v2 = tuple(int(x) for x in a2.split(',')); n = len(v1)
ns = {'np': np, 'itertools': itertools, 'kind': kind, 'n': n}
for name in ('orbit', 'canon'):
    i = src.index('def ' + name); j = src.index(chr(10) + 'def ', i + 1) if (chr(10) + 'def ') in src[i + 1:] else len(src)
    body = src[i:]; lines = body.split(chr(10)); keep = [lines[0]]
    for l in lines[1:]:
        if l.startswith(' ') or not l.strip(): keep.append(l)
        else: break
    exec(chr(10).join(keep), ns)
A = q * ns['orbit'](v1); B = p * ns['orbit'](v2); X = np.vstack([A, B]); nA = len(A)
idx = {tuple(x): i for i, x in enumerate(X.tolist())}
G = []
for pm in itertools.permutations(range(n)):
    for sg in itertools.product((1, -1), repeat=n):
        if kind == 'd' and sum(1 for g in sg if g < 0) % 2: continue
        G.append((pm, sg))
act = lambda g, x: tuple(g[1][i] * x[g[0][i]] for i in range(n))
for g in G[::7]:
    for x in X.tolist(): assert act(g, x) in idx, 'X not invariant'
reach = set()
for r in (0, nA):
    for g in G: reach.add(idx[act(g, X[r].tolist())])
assert len(reach) == len(X), 'representatives miss an orbit: %d of %d' % (len(reach), len(X))
D = ((X[:, None, :] - X[None, :, :]) ** 2).sum(-1)
bad = 0; checked = 0
for r in (0, nA):
    x0 = X[r].tolist(); stab = [g for g in G if act(g, x0) == tuple(x0)]
    for s in sorted(set(D[r].tolist()) - {0}):
        nb = np.flatnonzero(D[r] == s).tolist(); orb = {}
        for y in nb:
            if y in orb: continue
            o = {idx[act(g, X[y].tolist())] for g in stab}
            for z in o: orb[z] = y
        cls = {}
        for y in nb: cls.setdefault(ns['canon'](X[r], X[y]), set()).add(orb[y])
        for c, reps in cls.items():
            checked += 1
            if len(reps) > 1: bad += 1
print('kind', kind, v1, v2, p, q, 'N', len(X), 'canon classes', checked, 'UNSOUND' if bad else 'SOUND', bad)
