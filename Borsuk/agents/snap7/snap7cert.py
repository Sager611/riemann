#!/usr/bin/env python3
"""snap7cert: rigorous (interval) checks of the constants in SNAP7.md, and comparison of certified T^2 with the thresholds.
mpmath interval arithmetic (iv, 60 digits). Prints PASS/FAIL per claim. Usage: snap7cert.py [cert.json ...]"""
import sys, json
from fractions import Fraction as F
from mpmath import iv, mp
iv.dps = 60; mp.dps = 60
ok_all = True
def claim(name, cond):
    global ok_all
    ok_all &= bool(cond); print(('PASS ' if cond else 'FAIL ') + name)
def eps(r, d):
    R = iv.sqrt(r); Rp = iv.sqrt(r - d * d); t = d + iv.sqrt(1 - r + d * d); return (d + R - Rp) / (R + t)
top = lambda m: iv.mpf(m - 1) / (2 * m)
r0 = (5 - iv.sqrt(15)) / 4
claim('r0(7) in (0.2817, 9/32 = 0.28125 ... ) : r0 > 0.2817 and r0 > 9/32', (r0 > iv.mpf('0.2817')) and (r0 > iv.mpf(9) / 32))
claim('8 r0/9 > 1/4', 8 * r0 / 9 > iv.mpf(1) / 4)
claim('s(0.2817) = sqrt(.2817) + sqrt(.7183) > 1.378', iv.sqrt(iv.mpf('0.2817')) + iv.sqrt(iv.mpf('0.7183')) > iv.mpf('1.378'))
claim('sqrt(7/16) < 0.6615', iv.sqrt(iv.mpf(7) / 16) < iv.mpf('0.6615'))
claim('sqrt(r0) > 0.53 (R + R\' > 1)', iv.sqrt(r0) > iv.mpf('0.53'))
X = {}
for m in range(4, 9):
    for k in range(3, m):
        e1 = eps(top(m), iv.sqrt(top(m) - top(k)))
        a, b, c, dd = iv.sqrt(m - k), iv.sqrt(k * (m - 1)), iv.sqrt(m * (k - 1)), iv.sqrt(m * (k + 1))
        e2 = (a + b - c) / (b + a + dd)
        X[(m, k)] = 1 - e2
        same = (e1 - e2).a > -1e-50 and (e1 - e2).b < 1e-50
        if k == m - 1:
            same &= abs(float(((1 + iv.sqrt(1 - iv.mpf(2) / m)) / 2 - (1 - e1)).mid)) < 1e-40
        claim('closed form X_{%d->%d} = %.8f' % (m, k, float(X[(m, k)].mid)), same)
claim('X_{5->3} < sqrt(2/3)  (K9 bars the direct 5->3 reduction at the top)', X[(5, 3)] < iv.sqrt(iv.mpf(2) / 3))
claim('X_{6->3}, X_{7->3}, X_{8->3} < sqrt(2/3)', all(X[(m, 3)] < iv.sqrt(iv.mpf(2) / 3) for m in (6, 7, 8)))
for path in sys.argv[1:]:
    d = json.load(open(path)); T2 = F(d['T2']); k = d['M']; r = F(d['r'])
    T2i = iv.mpf(T2.numerator) / T2.denominator
    print('%s: row %d, r = %s, verified = %s, T >= %.9f' % (path, k, r, d.get('drat_verified'), float(iv.sqrt(T2i).a)))
    if r == F(k - 1, 2 * k):
        for m in range(k + 1, 9):
            print('   vs X_{%d->%d} = %.8f : %s' % (m, k, float(X[(m, k)].mid), 'T >= X (bars)' if T2i > X[(m, k)] ** 2 else ('T < X' if T2i < X[(m, k)] ** 2 else 'UNDECIDED')))
print('ALL PASS' if ok_all else 'SOME FAIL')
