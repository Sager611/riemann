"""fanverify5.py — verification of fancert5.py certificates (agent low5): no central simplex fan (apex o, Q in O(4)) splits Omega5.
For every leaf (chart box) re-checks, independently of the search code:
 - exact (Fractions): contacts on |p|^2 = R, pairwise <= 1; x, y (rounded to 1e-12 rationals) with |x|^2, |y|^2 < R, |x - p_a|^2 <= 1,
   |x - y|^2 >= 1;
 - interval arithmetic (mpmath.iv, 40 digits): for the chart-centre rotation Q0 and all j != i:
   <x, Q0 (u_i - u_j)> - |x| |u_i - u_j| (rho_L + rho_R) > 0, rho = Euclidean radius of the chart box (1-Lipschitz radial projection,
   ||L(q) - L(q0)|| = |q - q0|), the same for y. u = rows of geom5.simplex_dirs() (a float regular simplex; its Gram matrix differs
   from the exact one by < 1e-15, absorbed by the margin, see FANCERT.md);
 - coverage: per chart the leaves are interior-disjoint (pairwise check) with total volume 1 (exact dyadic half-widths), all 64 charts.
Usage: fanverify5.py CERT1.json [CERT2.json ...]"""
import sys, json, itertools
import numpy as np
from fractions import Fraction as Fr
from mpmath import iv
sys.path.insert(0, '.')
from geom5 import simplex_dirs
iv.dps = 40
U5 = simplex_dirs()
G = U5 @ U5.T; gram_err = np.abs(G - (1.25 * np.eye(5) - 0.25)).max()
def Lm(q):
    a, b, c, d = q; return [[a, -b, -c, -d], [b, a, -d, c], [c, d, a, -b], [d, -c, b, a]]
def Rm(q):
    a, b, c, d = q; return [[a, -b, -c, -d], [b, a, d, -c], [c, -d, a, b], [d, c, -b, a]]
def matmul(A, B): return [[sum(A[i][k] * B[k][j] for k in range(4)) for j in range(4)] for i in range(4)]
def chart_q(face, sign, a):
    v = [None] * 4; idx = [k for k in range(4) if k != face]; v[face] = iv.mpf(sign)
    for t, k in zip(a, idx): v[k] = iv.mpf(t)
    n = iv.sqrt(sum(t * t for t in v)); return [t / n for t in v]
ok = True; total = 0; charts = {}
Wv = [[[iv.mpf(float(U5[i][k] - U5[j][k])) for k in range(4)] for j in range(5) if j != i] for i in range(5)]
for fn in sys.argv[1:]:
    C = json.load(open(fn)); R = Fr(C['R']); P = [[Fr(t) for t in p] for p in C['contacts']]
    if not (len(P) == 5 and all(len(p) == 4 for p in P)): print('FAILED: contacts'); ok = False; continue
    ok &= all(sum(t * t for t in p) == R for p in P) and all(sum((a - b) ** 2 for a, b in zip(P[i], P[j])) <= 1 for i in range(5) for j in range(5))
    ok &= Fr(3, 10) <= R <= Fr(3, 8)
    for leaf in C['leaves']:
        comp, fL, fR, sR, cen, hw, i, x, y = leaf
        if not (comp in (0, 1) and fL in range(4) and fR in range(4) and sR in (1.0, -1.0) and len(cen) == 6 and len(hw) == 6 and i in range(5) and len(x) == 4 and len(y) == 4):
            print('MALFORMED'); ok = False; continue
        key = (comp, fL, fR, sR); charts.setdefault(key, []).append((cen, hw))
        xq = [Fr(round(t * 10 ** 12), 10 ** 12) for t in x]; yq = [Fr(round(t * 10 ** 12), 10 ** 12) for t in y]
        good = sum(t * t for t in xq) < R and sum(t * t for t in yq) < R
        good &= all(sum((a - b) ** 2 for a, b in zip(z, p)) <= 1 for z in (xq, yq) for p in P)
        good &= sum((a - b) ** 2 for a, b in zip(xq, yq)) >= 1
        qL = chart_q(fL, 1.0, cen[:3]); qR = chart_q(fR, sR, cen[3:]); qRc = [qR[0], -qR[1], -qR[2], -qR[3]]
        Q = matmul(Lm(qL), Rm(qRc))
        if comp == 1: Q = [[Q[a][b] * (1 if b == 0 else -1) for b in range(4)] for a in range(4)]
        rho = iv.sqrt(sum(iv.mpf(h) ** 2 for h in hw[:3])) + iv.sqrt(sum(iv.mpf(h) ** 2 for h in hw[3:]))
        for z in (xq, yq):
            zi = [iv.mpf(t) for t in z]; nz = iv.sqrt(sum(t * t for t in zi))
            for w in Wv[i]:
                Qw = [sum(Q[a][b] * w[b] for b in range(4)) for a in range(4)]
                val = sum(zi[a] * Qw[a] for a in range(4)) - nz * iv.sqrt(sum(t * t for t in w)) * (rho + iv.mpf(1e-12))
                good &= bool(val.a > 0)
        if not good: ok = False
        total += 1
# coverage per chart (exact dyadic volumes, pairwise interior disjointness)
for key, boxes in charts.items():
    vol = sum(np.prod([Fr(h) for h in hw]) for cen, hw in boxes)
    if vol != 1: print('chart volume', key, float(vol)); ok = False
    B = sorted([([Fr(c) - Fr(h) for c, h in zip(cen, hw)], [Fr(c) + Fr(h) for c, h in zip(cen, hw)]) for cen, hw in boxes], key=lambda b: b[0][0])
    for a in range(len(B)):
        for b in range(a + 1, len(B)):
            if B[b][0][0] >= B[a][1][0]: break
            if all(B[a][0][d] < B[b][1][d] and B[b][0][d] < B[a][1][d] for d in range(6)): print('overlap', key); ok = False; break
ok &= len(charts) == 64
print('leaves', total, 'charts', len(charts), 'simplex Gram error', gram_err, 'CERTIFICATE', 'VERIFIED' if ok else 'FAILED')
