#!/usr/bin/env python3
"""cex4: INDEPENDENT exact check of open3's Lemma X counterexample (open3/cex_points.txt; written without reading exact_cex.py).
Arithmetic: integers only.  Each coordinate a + b*sqrt3 (a, b rational) is scaled to a common denominator per point;
sign(A + B sqrt3) for integers A, B decided exactly.  Checks:
 (1) admissibility: |x|^2 <= 1/3 for all points; |x - y|^2 <= 1 for all pairs; first three points = unit triangle centred at 0;
 (2) unit pairs (edges) found exactly; N(v) = non-contacts at distance 1 from contact v;
 (3) TRI2, for each ordered contact pair (v, w) and k = j' - j in {1, 2, 3}: the union over cross edges (y in N(v), z in N(w)) of
     the rotation arcs alpha with b_y in [alpha, alpha + 90) and b_z in [alpha + 90k, alpha + 90k + 90) covers the circle
     (uniform half-open convention), and ALSO the OPEN arcs (b_y, b_z strictly inside their quarters) cover the circle, which
     means: blocked for every boundary convention (Theorem R's proof allows any partition of the b-circle into four 90-arcs).
Usage: x_check.py FILE"""
import sys, json, time
from fractions import Fraction as F
from math import gcd
t0 = time.time()
rows = []
for line in open(sys.argv[1]):
    s = line.split('#')[0].split()
    if len(s) == 8: rows.append([F(x) for x in s])
N = len(rows)
def lcm(a, b): return a // gcd(a, b) * b
# per point: integer vectors (A_i, B_i), coordinate_i = (A_i + B_i sqrt3) / D
P = []
for r in rows:
    D = 1
    for x in r: D = lcm(D, x.denominator)
    A = [int(r[2 * i] * D) for i in range(4)]; B = [int(r[2 * i + 1] * D) for i in range(4)]
    P.append((A, B, D))
def sgn(a, b):          # sign of a + b sqrt3, integers
    if a >= 0 and b >= 0: return (a > 0 or b > 0) and 1 or 0
    if a <= 0 and b <= 0: return -1
    t = a * a - 3 * b * b
    if a > 0: return (t > 0) - (t < 0)
    return (t < 0) - (t > 0)
def sq_minus(i, j, c):   # sign of |x_i - x_j|^2 - c  (c rational)
    Ai, Bi, Di = P[i]; Aj, Bj, Dj = P[j]
    # x_i - x_j = (Ai*Dj - Aj*Di + (Bi*Dj - Bj*Di) sqrt3) / (Di Dj)
    a = [Ai[k] * Dj - Aj[k] * Di for k in range(4)]; b = [Bi[k] * Dj - Bj[k] * Di for k in range(4)]
    sa = sum(a[k] * a[k] + 3 * b[k] * b[k] for k in range(4)); sb = sum(2 * a[k] * b[k] for k in range(4))
    den = (Di * Dj) ** 2
    c = F(c); return sgn(sa * c.denominator - c.numerator * den * 1, sb * c.denominator)
def norm_minus(i, c):
    A, B, D = P[i]; sa = sum(A[k] * A[k] + 3 * B[k] * B[k] for k in range(4)); sb = sum(2 * A[k] * B[k] for k in range(4))
    c = F(c); return sgn(sa * c.denominator - c.numerator * D * D, sb * c.denominator)
ok = True
# contacts
cont = [(F(0), F(0), F(0), F(1, 3)), (F(-1, 2), F(0), F(0), F(-1, 6)), (F(1, 2), F(0), F(0), F(-1, 6))]
for i in range(3):
    ok &= rows[i][0] == cont[i][0] and rows[i][1] == cont[i][1] and rows[i][2] == cont[i][2] and rows[i][3] == cont[i][3] and all(x == 0 for x in rows[i][4:])
ball = [norm_minus(i, F(1, 3)) for i in range(N)]
ok &= all(s <= 0 for s in ball)
edges = []
for i in range(N):
    for j in range(i + 1, N):
        s = sq_minus(i, j, 1)
        if s > 0: ok = False; print('PAIR > 1:', i, j)
        elif s == 0: edges.append((i, j))
t1 = time.time()
Nb = {v: set() for v in range(3)}
for i, j in edges:
    if i < 3 and j >= 3: Nb[i].add(j)
inter = sum(1 for v in range(3) for w in range(v + 1, 3) for _ in Nb[v] & Nb[w])
print(json.dumps({'N': N, 'admissible_exact': bool(ok), 'edges': len(edges), 'contact_neighbours': [len(Nb[v]) for v in range(3)],
                  'non_contacts_in_two_N': inter, 'sec_admissibility': round(t1 - t0, 1)}))
# b-vectors as integer pairs scaled per point: b = (A3 + B3 s3, A4 + B4 s3)/D; direction unaffected by 1/D
def bvec(i): A, B, D = P[i]; return ((A[2], B[2]), (A[3], B[3]))
def mul(x, y): return (x[0] * y[0] + 3 * x[1] * y[1], x[0] * y[1] + x[1] * y[0])
def sub(x, y): return (x[0] - y[0], x[1] - y[1])
def cross(u, v): return sgn(*sub(mul(u[0], v[1]), mul(u[1], v[0])))
def dotp(u, v): s = (mul(u[0], v[0])[0] + mul(u[1], v[1])[0], mul(u[0], v[0])[1] + mul(u[1], v[1])[1]); return sgn(*s)
def rot(u, k):          # rotate by k*90 deg ccw
    for _ in range(k % 4): u = ((-u[1][0], -u[1][1]), u[0])
    return u
eset = set(edges)
res = {}
for v in range(3):
    for w in range(3):
        if v == w: continue
        cr = [(y, z) for y in Nb[v] for z in Nb[w] if (min(y, z), max(y, z)) in eset]
        for k in (1, 2, 3):
            arcs = []       # arc = (start s, end e): rotations alpha in (s, e] ; e = s rotated by <= 90
            for y, z in cr:
                by, bz = bvec(y), bvec(z)
                s1, e1 = rot(by, -1), by                     # alpha in (b_y - 90, b_y]
                s2, e2 = rot(bz, -k - 1), rot(bz, -k)        # alpha in (b_z - 90k - 90, b_z - 90k]
                if dotp(s1, s2) <= 0: continue               # starts >= 90 apart: empty intersection
                if cross(s1, s2) >= 0: arcs.append((s2, e1))
                else: arcs.append((s1, e2))
            def covers(strict):
                for (s, e) in arcs:
                    hit = False
                    for (s2, e2) in arcs:
                        if cross(s2, s) > 0 and (cross(s, e2) > 0 or (not strict and cross(s, e2) == 0 and dotp(s, e2) > 0)):
                            hit = True; break
                    if not hit: return False
                return len(arcs) > 0
            res['%d%d k%d' % (v, w, k)] = (len(cr), len(arcs), covers(False), covers(True))
print(json.dumps(res))
allc = all(x[2] for x in res.values()); allo = all(x[3] for x in res.values())
print(json.dumps({'TRI2_blocked_uniform_halfopen': allc, 'TRI2_blocked_every_convention(open arcs cover)': allo, 'sec': round(time.time() - t0, 1)}))
