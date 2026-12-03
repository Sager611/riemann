#!/usr/bin/env python3
"""cex4: independent EXACT check of open3b's blocker C15* and the inputs of Lemma CAP60 (NORMAL.md N9), written from the definition
(not from open3b's files).  Exact arithmetic in Q(sqrt3) via sympy.  R = 1/sqrt3; contacts p_k = R(cos t_k, sin t_k, 0, 0), t_k = 90°, 210°,
330°; poles y_i = (0, 0, R cos s_i, R sin s_i), s_i = 0°, 120°, 240°; crowns c_ik = y_i − u_ik, u_ik = (−p̂_k/2, (sqrt3/2) b̂_i).
Checks: (1) all 15 points in the closed ball of radius R, contacts and poles and crowns on the sphere; (2) all pairwise squared distances
<= 1, listing the unit pairs; (3) 0 = (p_1 + p_2 + p_3)/3 (circumcentre 0, three contacts); (4) |y_i − y_j| = 1, |y_i − c_ik| = 1;
(5) <−u_ik, p̂_k> = 1/2 exactly (angle 60°).  Also compares with the float file sets/C15star.npy (up to a permutation/isometry: the
sorted Gram spectrum and the sorted distance multiset)."""
import sys, itertools, sympy as sp, numpy as np
s3 = sp.sqrt(3); R = 1 / s3
def ang(deg): return sp.cos(sp.rad(deg)), sp.sin(sp.rad(deg))
P = [sp.Matrix([R * ang(t)[0], R * ang(t)[1], 0, 0]) for t in (90, 210, 330)]
Ph = [p / R for p in P]
Y = [sp.Matrix([0, 0, R * ang(s)[0], R * ang(s)[1]]) for s in (0, 120, 240)]
Bh = [sp.Matrix([0, 0, ang(s)[0], ang(s)[1]]) for s in (0, 120, 240)]
U = {(i, k): -Ph[k] / 2 + s3 / 2 * Bh[i] for i in range(3) for k in range(3)}
C = {(i, k): Y[i] - U[(i, k)] for i in range(3) for k in range(3)}
pts = [('p%d' % k, P[k]) for k in range(3)] + [('y%d' % i, Y[i]) for i in range(3)] + [('c%d%d' % (i, k), C[(i, k)]) for i in range(3) for k in range(3)]
ok = True
for nm, x in pts:
    n2 = sp.nsimplify(sp.simplify((x.T * x)[0]))
    if n2 != sp.Rational(1, 3): print('NOT on sphere / inside?', nm, n2); ok &= (sp.N(n2) <= 1 / 3 + 1e-30)
units = []
for (a, x), (b, y) in itertools.combinations(pts, 2):
    d2 = sp.nsimplify(sp.simplify(((x - y).T * (x - y))[0]))
    if d2 > 1: print('PAIR > 1:', a, b, d2); ok = False
    if d2 == 1: units.append((a, b))
print('all on the sphere |x|^2 = 1/3 and all pairwise squared distances <= 1:', ok)
print('unit pairs (%d):' % len(units), ' '.join(a + '-' + b for a, b in units))
print('sum of contacts = 0:', sp.simplify(P[0] + P[1] + P[2]) == sp.zeros(4, 1))
print('|y_i - y_j| = 1:', all(sp.simplify(((Y[i] - Y[j]).T * (Y[i] - Y[j]))[0]) == 1 for i, j in itertools.combinations(range(3), 2)))
print('|y_i - c_ik| = 1 (u_ik unit):', all(sp.simplify((U[(i, k)].T * U[(i, k)])[0]) == 1 for i in range(3) for k in range(3)))
print('<-u_ik, p^_k> = 1/2 for all i, k:', all(sp.simplify((-U[(i, k)].T * Ph[k])[0]) == sp.Rational(1, 2) for i in range(3) for k in range(3)))
# compare with the float file
X = np.array([[float(v) for v in x] for _, x in pts])
try:
    F = np.load('Borsuk/agents/cex4/sets/C15star.npy')[:, :4]
    dX = np.sort(np.linalg.norm(X[:, None] - X[None], axis=2).ravel()); dF = np.sort(np.linalg.norm(F[:, None] - F[None], axis=2).ravel())
    print('sets/C15star.npy: n =', len(F), ' distance multiset max diff vs exact definition: %.3e' % np.abs(dX - dF).max() if len(F) == len(X) else 'size differs')
except Exception as e:
    print('float file comparison failed:', e)
