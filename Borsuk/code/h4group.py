#!/usr/bin/env python3
"""H4 (order 14400) as 4x4 float matrices: reflections in the 120 roots of d1.icosians(), closed by BFS.
Saves [local file] and checks that every cached H4 orbit (orb_H4_*.npy) is invariant."""
import os as _paths_os
import sys, glob, numpy as np
sys.path.insert(0, 'Borsuk/code')
import d1
d1.set_field('Q5'); wf = d1.WF['Q5']
R = np.array([[float(u.a) + float(u.b) * wf for u in r] for r in d1.icosians()])
R /= np.linalg.norm(R, axis=1)[:, None]
refl = [np.eye(4) - 2 * np.outer(r, r) for r in R]
key = lambda M: tuple(np.round(M, 7).ravel())
G = {key(np.eye(4)): np.eye(4)}; frontier = [np.eye(4)]
while frontier:
    nf = []
    for M in frontier:
        for S in refl:
            P = S @ M; k = key(P)
            if k not in G: G[k] = P; nf.append(P)
    frontier = nf
    if len(G) > 20000: break
Gm = np.array(list(G.values())); print('order', len(Gm))
np.save((_paths_os.environ.get('RIEMANN_PATH_660F83CFA0', 'input-660f83cfa0.npy')), Gm)
for fn in sorted(glob.glob((_paths_os.environ.get('RIEMANN_PATH_F39A52063E', 'input-f39a52063e.npy')))):
    X = np.load(fn); S = {tuple(np.round(x, 6)) for x in X}
    ok = all(tuple(np.round(g @ X[0], 6)) in S for g in Gm[::97])
    print(fn, len(X), 'invariant(sample)', ok)
