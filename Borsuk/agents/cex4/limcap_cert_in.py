#!/usr/bin/env python3
"""cert4 input for the contacts-only cap rule on the limit body Omega_4(Q) (regular unit tetrahedron, r = 3/8):
body 0 = cap {x4 <= C}, body 1 = cylinder of q_1 {x4 >= C} cap Voronoi sector of q_1 (others congruent by symmetry).
Balls inflated by 1e-12 (outward), so the certificate covers the exact body.  Usage: limcap_cert_in.py C target MODE(D|M) > in.txt"""
import sys, numpy as np
C, target, mode = float(sys.argv[1]), float(sys.argv[2]), sys.argv[3]
T = np.array([[1, 1, 1], [1, -1, -1], [-1, 1, -1], [-1, -1, 1]], float) / np.sqrt(8)
Q = np.c_[T, np.zeros(4)]
balls = ['0 0 0 0 %.17g' % (0.375 + 1e-12)] + ['%.17g %.17g %.17g %.17g %.17g' % (*q, 1 + 1e-12) for q in Q]
cap = ['0 0 0 1 %.17g' % C]
cyl = ['0 0 0 -1 %.17g' % (-C)] + ['%.17g %.17g %.17g %.17g 0' % tuple(Q[j] - Q[0]) for j in range(1, 4)]
print(2)
print(len(balls), len(cap)); print('\n'.join(balls)); print('\n'.join(cap))
print(len(balls), len(cyl)); print('\n'.join(balls)); print('\n'.join(cyl))
print(2)
if mode == 'D':
    print('D 0 0 %.6f 0.62 4000000' % target); print('D 1 1 %.6f 0.62 4000000' % target)
else:
    print('M 0 0 0.002 0.62 4000000'); print('M 1 1 0.002 0.62 4000000')
