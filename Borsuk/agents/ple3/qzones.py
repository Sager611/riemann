r"""qzones.py - (NUMERICAL) zone statistics of Q-edges in a set: for short Q-edges (b-angle < 120) list endpoint zones (|u|, |b|), and
for every Q-point the |u| of its same-cell partners.  usage: qzones.py files..."""
import sys, os, math; sys.path.insert(0, os.path.dirname(__file__))
import numpy as np
import plelib
for f in sys.argv[1:]:
    Z = plelib.frame(plelib.load(f)); S = plelib.Setup(Z); Q = S.Q
    if len(Q) == 0: continue
    un = np.linalg.norm(S.u, axis=1)
    sub = S.far[np.ix_(Q, Q)]; I, J = np.nonzero(np.triu(sub, 1)); I, J = Q[I], Q[J]
    d = np.abs(S.phi[I] - S.phi[J]) % 360; d = np.minimum(d, 360 - d)
    sm = S.same[I, J]
    short = (~sm) & (d < 120)
    print(f'{os.path.basename(f)}: r {S.r:.4f} |Q| {len(Q)} Q-edges {len(I)} short-cross {int(short.sum())} same {int(sm.sum())}')
    if short.any():
        for i, j, dd in list(zip(I[short], J[short], d[short]))[:12]:
            pi = [int(w) for w in S.pidx if S.far[i, w] and S.same[i, w]]; pj = [int(w) for w in S.pidx if S.far[j, w] and S.same[j, w]]
            print(f'   d {dd:6.1f}: x |u| {un[i]:.3f} |b| {S.bn[i]:.3f} cell {S.vor[i]} partners |u| {np.round(un[pi],3).tolist()[:5]}  |  y |u| {un[j]:.3f} |b| {S.bn[j]:.3f} cell {S.vor[j]} partners |u| {np.round(un[pj],3).tolist()[:5]}')
    # histogram of Q-point |u|
    h = np.histogram(un[Q], bins=[0, 0.05, 0.1, 0.2, 0.3, 0.4, 0.6])[0]
    print('   |u| histogram of Q [0,.05,.1,.2,.3,.4,.6]:', h.tolist())
