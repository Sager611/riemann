#!/usr/bin/env python3
"""cex4 FIXED-RULE BARRIER probe: chromatic number of the exact 120°-graph (unit distance on the circumsphere at r = 1/3) induced on
600-cell / 24-cell vertices inside Ω₃ (angle <= 120° from the three contacts, contacts = a vertex triangle).  Exact: vertices in
Q(√5)/2 coordinates; edges by exact inner product −1/2 (floats with tolerance 1e-9 suffice for detection, verified by sympy later)."""
import itertools, numpy as np, sys
from pysat.solvers import Cadical153
phi = (1 + 5 ** 0.5) / 2
V = set()
for i in range(4):
    for s in (1, -1):
        v = [0.0] * 4; v[i] = s; V.add(tuple(v))
for sg in itertools.product((0.5, -0.5), repeat=4): V.add(sg)
def even_perms(t):
    out = []
    for p in itertools.permutations(range(4)):
        inv = sum(1 for i in range(4) for j in range(i + 1, 4) if p[i] > p[j])
        if inv % 2 == 0: out.append(tuple(t[p[k]] for k in range(4)))
    return out
for sg in itertools.product((1, -1), repeat=3):
    base = (sg[0] * phi / 2, sg[1] * 0.5, sg[2] / (2 * phi), 0.0)
    for q in even_perms(base): V.add(tuple(round(x, 12) for x in q))
V = np.array(sorted(V)); print('600-cell vertices', len(V))
G = V @ V.T
a = np.array([1.0, 0, 0, 0]); b = np.array([-0.5, 0.5, 0.5, 0.5]); c = np.array([-0.5, -0.5, -0.5, -0.5])
assert abs(a @ b + 0.5) < 1e-12 and abs(a @ c + 0.5) < 1e-12 and abs(b @ c + 0.5) < 1e-12 and np.allclose(a + b + c, 0)
def chi_test(P, kmax=6, label=''):
    n = len(P); E = [(i, j) for i in range(n) for j in range(i + 1, n) if abs(P[i] @ P[j] + 0.5) < 1e-9]
    res = {}
    for k in (4, 5):
        s = Cadical153(); var = lambda v, c: v * k + c + 1
        for v in range(n): s.add_clause([var(v, c) for c in range(k)])
        for (i, j) in E:
            for c in range(k): s.add_clause([-var(i, c), -var(j, c)])
        s.add_clause([var(0, 0)])
        res[k] = s.solve(); s.delete()
    print('%s: %d points, %d edges (120°), 4-col %s, 5-col %s' % (label, n, len(E), res[4], res[5]), flush=True)
    return res
chi_test(V, label='full 600-cell')
inside = [v for v in V if v @ a >= -0.5 - 1e-12 and v @ b >= -0.5 - 1e-12 and v @ c >= -0.5 - 1e-12]
chi_test(np.array(inside), label='600-cell ∩ Ω₃ (contacts a,b,c)')
IN = np.array(inside)
# rotated copies in Π = span(a,b)^⊥ (fix the contacts): find offsets Δθ creating many cross 120° pairs
Wb = np.linalg.qr(np.c_[a, b])[0]; Pfull = np.linalg.qr(np.c_[a, b, np.eye(4)])[0]; Pb = Pfull[:, 2:4]
w = IN @ Wb; pz = IN @ Pb; rho = np.linalg.norm(pz, axis=1); ang = np.arctan2(pz[:, 1], pz[:, 0])
offs = []
for i in range(len(IN)):
    for j in range(len(IN)):
        if rho[i] < 1e-9 or rho[j] < 1e-9: continue
        cval = (-0.5 - w[i] @ w[j]) / (rho[i] * rho[j])
        if abs(cval) <= 1:
            t = np.arccos(cval)
            for s in (t, -t): offs.append(np.degrees((s - (ang[j] - ang[i])) % (2 * np.pi)))
offs = np.round(np.array(offs), 6) % 360
u, cnt = np.unique(offs, return_counts=True); order = np.argsort(-cnt)
print('top offsets (deg, #ordered pairs):', [(float(u[k]), int(cnt[k])) for k in order[:12]])
def rotP(P, deg):
    t = np.radians(deg); Rm = np.array([[np.cos(t), -np.sin(t)], [np.sin(t), np.cos(t)]])
    return (P @ Wb) @ Wb.T + ((P @ Pb) @ Rm.T) @ Pb.T
for kk in order[:12]:
    dth = float(u[kk])
    if min(dth % 36, 36 - dth % 36) < 1e-6: continue
    U2 = np.vstack([IN, rotP(IN, dth)]); U2 = np.unique(np.round(U2, 10), axis=0)
    chi_test(U2, label='2 copies, offset %.4f' % dth)
    U3 = np.unique(np.round(np.vstack([IN, rotP(IN, dth), rotP(IN, 2 * dth)]), 10), axis=0)
    chi_test(U3, label='3 copies, offset %.4f' % dth)
V24 = np.array([v for v in V if abs(abs(v[0]) - 0.5) < 1e-9 or abs(abs(v[0]) - 1) < 1e-9 or (abs(v[0]) < 1e-9 and max(abs(v)) == 1)])
