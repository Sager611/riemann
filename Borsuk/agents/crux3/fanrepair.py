#!/usr/bin/env python3
"""fanrepair.py (agent crux3): patch-extension test for central fans.  For a set X and a Haar rotation Q, the fan colours X by closed
cells; a cell is BAD if it holds a pair at distance >= T.  Repair = recolour ONLY the points of the bad cells (any of 5 colours), keeping
all other points' colours, so that no colour class holds a pair at distance >= T (SAT, Cadical).  Reports, over NROT rotations:
P(N = 0), P(N = j) and the repair success rate for each N >= 1; also 'repair1' = success when recolouring only the points of bad cells
that lie in a T-pair inside their cell (minimal patch).
Usage: fanrepair.py T NROT SEED FILE...   (files: points / points_float / low5 SCALE format / .npy)"""
import sys, json, numpy as np
from fractions import Fraction as Fr
from pysat.solvers import Cadical195
T, NROT, seed = float(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3])
s5 = np.sqrt(5); V5 = np.vstack([s5 / 2 * np.eye(4) + (1 - s5) / 8, -0.5 * np.ones((1, 4))]); V5 /= np.linalg.norm(V5, axis=1, keepdims=True)
def load(fn):
    if fn.endswith('.npy'): return np.load(fn)[:, :4]
    J = json.load(open(fn))
    if 'points_float' in J: return np.array(J['points_float'])
    if 'SCALE' in J: S = Fr(J['SCALE']); return np.array([[float(Fr(c)) for c in p] for p in J.get('contacts', [])] + [[float(Fr(c) / S) for c in p] for p in J['points']])
    X = np.array([[float(Fr(c)) for c in p] for p in J['points']]); return X / 3e16 if np.abs(X).max() > 10 else X
def solve(n, E, fixed, free):
    # vars: point i colour c -> 5*i + c + 1 for free points
    idx = {p: k for k, p in enumerate(free)}; s = Cadical195()
    for p in free:
        b = 5 * idx[p]; s.add_clause([b + c + 1 for c in range(5)])
        for c in range(5):
            for d in range(c + 1, 5): s.add_clause([-(b + c + 1), -(b + d + 1)])
    for (i, j) in E:
        fi, fj = i in idx, j in idx
        if fi and fj:
            for c in range(5): s.add_clause([-(5 * idx[i] + c + 1), -(5 * idx[j] + c + 1)])
        elif fi: s.add_clause([-(5 * idx[i] + fixed[j] + 1)])
        elif fj: s.add_clause([-(5 * idx[j] + fixed[i] + 1)])
        elif fixed[i] == fixed[j]: s.delete(); return False
    ok = s.solve(); s.delete(); return bool(ok)
rng = np.random.default_rng(seed)
for fn in sys.argv[4:]:
    X = load(fn); n = len(X); D = np.sqrt(((X[:, None] - X[None]) ** 2).sum(-1)); I, J2 = np.nonzero(np.triu(D >= T, 1)); E = list(zip(I.tolist(), J2.tolist()))
    M = rng.normal(size=(NROT, 4, 4)); Qs, Rs = np.linalg.qr(M); H = Qs * np.sign(np.diagonal(Rs, axis1=1, axis2=2))[:, None, :]
    stats = {}; 
    for q in range(NROT):
        cl = np.argmax(X @ (V5 @ H[q].T).T, 1)
        same = cl[I] == cl[J2]; badcells = sorted(set(cl[I[same]].tolist())); N = len(badcells)
        st = stats.setdefault(N, [0, 0, 0])
        st[0] += 1
        if N == 0: continue
        free = [i for i in range(n) if cl[i] in badcells]
        st[1] += solve(n, E, cl.tolist(), free)
        free1 = sorted(set(I[same].tolist()) | set(J2[same].tolist()))
        st[2] += solve(n, E, cl.tolist(), free1)
    out = {'set': fn.split('/')[-1], 'n': n, 'T': T, 'NROT': NROT}
    for N in sorted(stats):
        a, b, c = stats[N]; out['N%d' % N] = round(a / NROT, 3)
        if N: out['rep%d' % N] = round(b / a, 3); out['rep1_%d' % N] = round(c / a, 3)
    print(json.dumps(out), flush=True)
