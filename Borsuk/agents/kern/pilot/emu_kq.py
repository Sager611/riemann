#!/usr/bin/env python3
"""Emulate KT4Core's lazy KQ arithmetic in Python on the T4 first leaf of tree 14: bit sizes (agent kern)."""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)) + '/..')
from fractions import Fraction as Fr
from t4parse import read_cert_string, parse_trees, Leaf, Node, QF
from math import isqrt
mx = [0]
class K:
    __slots__ = ('p', 'n', 'd')
    def __init__(s, p, n, d): s.p, s.n, s.d = p, n, d; mx[0] = max(mx[0], p.bit_length(), n.bit_length(), d.bit_length())
    def __add__(x, y):
        if x.d == y.d: return K(x.p + y.p, x.n + y.n, x.d)
        return K(x.p * y.d + y.p * x.d, x.n * y.d + y.n * x.d, x.d * y.d)
    def __sub__(x, y):
        if x.d == y.d: return K(x.p + y.n, x.n + y.p, x.d)
        return K(x.p * y.d + y.n * x.d, x.n * y.d + y.p * x.d, x.d * y.d)
    def __mul__(x, y): return K(x.p * y.p + x.n * y.n, x.p * y.n + x.n * y.p, x.d * y.d)
    def __truediv__(x, y):
        if y.n < y.p: return K(x.p * y.d, x.n * y.d, x.d * (y.p - y.n))
        if y.p < y.n: return K(x.n * y.d, x.p * y.d, x.d * (y.n - y.p))
        return K(0, 0, 1)
    def neg(x): return K(x.n, x.p, x.d)
    def val(x): return Fr(x.p - x.n, x.d)
def kf(fr):
    fr = Fr(fr); return K(max(fr.numerator, 0), max(-fr.numerator, 0), fr.denominator)
Z = kf(0); ONE = kf(1); TWO = kf(2); FOUR = kf(4)
def qf(M, x, y):
    a00, a01, a02, a11, a12, a22 = M
    return x[0] * (a00 * y[0] + a01 * y[1] + a02 * y[2]) + x[1] * (a01 * y[0] + a11 * y[1] + a12 * y[2]) + x[2] * (a02 * y[0] + a12 * y[1] + a22 * y[2])
def Gb(M, r, zt, zb, a, d):
    t0, t1, t2, t3, t4, f0, k0, f1, k1, f2, k2, ft, kt, fb, kb = a
    w = [d[0] + (k0 - f0 * d[0]) - TWO * t2, d[1] + (k1 - f1 * d[1]) - TWO * t3, d[2] + (k2 - f2 * d[2]) - TWO * t4]
    mt = kt + ft * d[3]; mb = kb - fb * d[3]; tp = t1 + t2 + t3 + t4; u = d[3] - mt + mb
    return (qf(M, w, w) + TWO * tp * (w[0] * M[0] + w[1] * M[3] + w[2] * M[5]) + FOUR * (tp * tp) * r + u * u) / (FOUR * (t0 + t1 + t2 + t3 + t4)) + t0 * r + tp * (ONE - r) + mt * zt - mb * zb
def sqrtUp(N):
    num = max(N.p - N.n, 0) * 4 ** 64
    v = (num + N.d - 1) // N.d
    return K(isqrt(v) + 1, 0, 2 ** 64)
ts = parse_trees(read_cert_string('../../lean6/T4Cell_0369.lean', 'certData'), 16)
t = ts[14]; c = [Fr(0)] * 3; s = [Fr(1)] * 3
while isinstance(t, Node):
    c[t.ax] -= s[t.ax] / 2; s[t.ax] /= 2; t = t.l
cand = lambda v: [kf(Fr(x, 2 ** 28) if q else Fr(x)) for x, q in zip(v, QF)]
a, b = cand(t.a), cand(t.b)
T = [kf(x) for x in [Fr(1), Fr(-5200308914369309, 9007199254740992), Fr(-3677173697615391, 9007199254740992), Fr(5200308914369309, 4503599627370496), Fr(-114911678050481, 281474976710656), Fr(2757880273211543, 2251799813685248)]]
D = kf(Fr(1653, 16384)); C = kf(Fr(-7, 32))
cK = [kf(x) for x in c]; sK = [kf(x) for x in s]
def TQ(u): return [T[0] * u[0] + T[1] * u[1] + T[2] * u[2], T[3] * u[1] + T[4] * u[2], T[5] * u[2], u[3]]
k, sg = 3, kf(-1)
def ins(cc): return [cc[0], cc[1], cc[2], sg]
d0 = TQ(ins(cK))
mx[0] = 0
vals = []
for i in range(8):
    cs = [(-1 if (i >> j) & 1 == 0 else 1) for j in range(3)]
    corner = [cK[j] + kf(cs[j]) * sK[j] for j in range(3)]
    d = TQ(ins(corner))
    for v in range(7):
        # vertex matrix
        q = [[ONE] * 4 for _ in range(4)]
        if v > 0:
            pa = [0, 0, 0, 1, 1, 2][v - 1]; pb = [1, 2, 3, 2, 3, 3][v - 1]
            q[pa][pb] = ONE - D; q[pb][pa] = ONE - D
        def g(j, kk): return q[0][j + 1] if j == kk else (q[0][j + 1] + q[0][kk + 1] - q[j + 1][kk + 1]) / TWO
        M = [g(0, 0), g(0, 1), g(0, 2), g(1, 1), g(1, 2), g(2, 2)]
        r = kf(Fr(3, 8)) if v == 0 else (kf(3) + D) / (FOUR * (TWO + D))
        zt, zb = C, Z  # cap cell
        lv = Gb(M, r, zt, zb, a, d) + Gb(M, r, zt, zb, b, [x.neg() for x in d]) - (qf(M, d0, d) + d0[3] * d[3]) / sqrtUp(qf(M, d0, d0) + d0[3] * d0[3])
        vals.append(lv)
print('max bits of any intermediate', mx[0])
print('final value bits p n d:', max(x.p.bit_length() for x in vals), max(x.d.bit_length() for x in vals))
print('all negative:', all(x.val() < 0 for x in vals))
