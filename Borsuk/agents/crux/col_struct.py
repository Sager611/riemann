#!/usr/bin/env python3
"""Structure of a saved type-3 colouring (npy: x1..x4, colour). Usage: col_struct.py FILE R A12 A23"""
import sys, numpy as np
A = np.load(sys.argv[1]); Z, zc = A[:, :4], A[:, 4].astype(int)
r = float(sys.argv[2]); R = np.sqrt(r); A12, A23 = float(sys.argv[3]), float(sys.argv[4])
ang = np.radians([0, A12, A12 + A23]); P = np.c_[R * np.cos(ang), R * np.sin(ang)]
a = Z[:, :2]; b = Z[:, 2:]; ra = np.linalg.norm(a, axis=1); rb = np.linalg.norm(b, axis=1)
near = np.argmax(a @ P.T / R, 1)                                   # a-sector (nearest contact direction)
bang = (np.degrees(np.arctan2(b[:, 1], b[:, 0])) + 360) % 360       # b-angle from e3 toward e4
print('n', len(Z), 'class sizes', np.bincount(zc, minlength=5).tolist())
for j in range(5):
    m = zc == j
    Y = Z[m]; G = Y @ Y.T; nn = np.diag(G); dm = np.sqrt(max(0, (nn[:, None] + nn[None] - 2 * G).max()))
    print('class %d n %d diam %.4f |a| %.2f-%.2f |b| %.2f-%.2f' % (j, m.sum(), dm, ra[m].min(), ra[m].max(), rb[m].min(), rb[m].max()))
    # joint histogram: a-sector (only if |a| > 0.15) x b-angle bins of 45 deg (only if |b| > 0.2)
    H = np.zeros((4, 8), int)
    for s, ba, ra_, rb_ in zip(near[m], bang[m], ra[m], rb[m]):
        row = s if ra_ > 0.15 else 3
        col = int(ba // 45) if rb_ > 0.2 else None
        if col is not None: H[row, col] += 1
    print('   rows: a-sector P1,P2,P3,(|a|<.15); cols: b-angle 0-45,...,315-360 (|b|>.2)')
    for row in H: print('   ', ' '.join('%4d' % v for v in row))
    # points with small |b|: a-sector histogram
    sm = m & (rb <= 0.2)
    print('   |b|<=.2: a-sector counts', np.bincount(near[sm], minlength=3).tolist())
