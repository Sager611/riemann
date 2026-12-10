#!/usr/bin/env python3
"""cert3u.py (agent crux3; by-product for the Open3 lane): EXACT certificate that Open3Fin(eta) (lean/FiniteMargin.lean: finite sets of
diam <= 1 with smallest ball B(0,R), R^2 = 1/3, and a 3-contact representation) FAILS for eta > 1 - T, at the three-contact crux:
contacts p_1 = (1/sqrt3, 0, 0, 0), p_2 = (-1/(2 sqrt3), 1/2, 0, 0), p_3 = (-1/(2 sqrt3), -1/2, 0, 0) (unit equilateral triangle on a great
circle; 0 = (p_1 + p_2 + p_3)/3), plus rational points Z (here: the non-contact points of a cert4u family certificate, whose near-degenerate
contacts q_1, q_4 merge into p_1 at delta = eps = 0).  Exact arithmetic: rationals, and Q(sqrt3) sign tests for contact distances.
Checks: Z strictly inside B(0,R); all distances <= 1; far graph at T (all pairs with distance >= T, contacts included) not 5-colourable
(kissat + drat-trim).  Usage: cert3u.py CERT4U_FAMILY.json Tnum Tden OUTPREFIX"""
import os as _paths_os
from shutil import which as _paths_which
import sys, json, subprocess, time
from fractions import Fraction as Fr
Tn, Td = int(sys.argv[2]), int(sys.argv[3]); OUT = sys.argv[4]; t0 = time.time()
if sys.argv[1].endswith('.npy'):    # float set with the three contacts first: shrink the others by 1 - 1e-7, round to 1/(3*10^16)
    import numpy as np
    Yf = np.load(sys.argv[1])[:, :4]; Dn = 3 * 10 ** 16
    J = {'points': [['0'] * 4] * 4 + [[str(Fr(int(round(float(v) * (1 - 1e-7) * Dn)), Dn)) for v in y] for y in Yf[3:]]}
else:
    J = json.load(open(sys.argv[1]))
KIS = (_paths_os.environ.get('KISSAT', _paths_which('kissat') or 'kissat')); DT = (_paths_os.environ.get('DRAT_TRIM', _paths_which('drat-trim') or 'drat-trim'))
Z = [[Fr(c) for c in x] for x in J['points'][4:]]; n = 3 + len(Z); T2 = Fr(Tn * Tn, Td * Td)
def sgn(A, B):          # sign of A + B sqrt3, A, B rational
    if A >= 0 and B >= 0: return 1 if (A > 0 or B > 0) else 0
    if A <= 0 and B <= 0: return -1
    d = A * A - 3 * B * B
    if d == 0: return 0
    return (1 if A > 0 else -1) if d > 0 else (1 if B > 0 else -1)
def dcontact(k, z):     # |z - p_k|^2 = |z|^2 - 2<z, p_k> + 1/3 as (A, B): A + B sqrt3
    n2 = sum(c * c for c in z)
    if k == 0: return (n2 + Fr(1, 3), -Fr(2, 3) * z[0])                 # <z,p1> = (z1/3) sqrt3
    s = 1 if k == 1 else -1                                              # <z,p2/3> = -(z1/6) sqrt3 +- z2/2
    return (n2 + Fr(1, 3) - s * z[1], Fr(1, 3) * z[0])
assert all(sum(c * c for c in z) < Fr(1, 3) for z in Z)
d2 = lambda x, y: sum((a - b) ** 2 for a, b in zip(x, y))
E = [(0, 1), (0, 2), (1, 2)] if Fr(1) >= T2 else []                    # contact triangle: side exactly 1
for k in range(3):
    for j, z in enumerate(Z):
        A, B = dcontact(k, z); assert sgn(A - 1, B) <= 0, 'contact distance > 1'
        if sgn(A - T2, B) >= 0: E.append((k, 3 + j))
for i in range(len(Z)):
    for j in range(i + 1, len(Z)):
        d = d2(Z[i], Z[j]); assert d <= 1
        if d >= T2: E.append((3 + i, 3 + j))
v = lambda a, c: 5 * a + c + 1
cl = [[v(a, c) for c in range(5)] for a in range(n)] + [[-v(a, c), -v(b, c)] for a, b in E for c in range(5)]
with open(OUT + '.cnf', 'w') as f:
    f.write('p cnf %d %d\n' % (5 * n, len(cl)))
    for c in cl: f.write(' '.join(map(str, c)) + ' 0\n')
rk = subprocess.run([KIS, '-q', OUT + '.cnf', OUT + '.drat', '--no-binary'], capture_output=True, text=True).returncode
dt = subprocess.run([DT, OUT + '.cnf', OUT + '.drat'], capture_output=True, text=True).stdout if rk == 20 else ''
res = {'claim': 'type-3 crux set (contacts p_1..p_3 in Q(sqrt3), R^2 = 1/3, weights 1/3, only contacts on the sphere, diam <= 1) whose far graph at T is not 5-colourable => Open3Fin(eta) false for eta > 1 - T',
       'T': '%d/%d' % (Tn, Td), 'n_points': n, 'far_edges': len(E), 'kissat_rc': rk, 'drat_trim': 's VERIFIED' if 's VERIFIED' in dt else dt[-200:],
       'sec': round(time.time() - t0, 1), 'Z': J['points'][4:]}
json.dump(res, open(OUT + '.json', 'w')); print(json.dumps({k: res[k] for k in res if k != 'Z'}), flush=True)
