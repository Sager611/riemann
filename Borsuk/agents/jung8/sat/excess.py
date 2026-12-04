#!/usr/bin/env python3
"""jung8: exact excess pairs (Q(sqrt6)) for fixed partitions of W in the K8-straddling case.
(1) two-cap rule, prism band cross pair: x = Delta+ two-level point, level set S∪{+} (S = 5-set of V, k=6),
    y = Delta- two-level point, level set U∪{-} (U = 4-set, k=5), |S∩U| = 1: same prism cell, x on top-cap boundary,
    y on bottom-cap boundary, |x-y|^2 > 1.
(2) deep region: two Delta+ points, level sets U, V\\U (k=4, apex low), both on ∂B(a+,1): |x-y|^2 > 1."""
import json, sys
sys.path.insert(0, __file__.rsplit('/', 1)[0])
from fractions import Fraction as F
from q6 import add, sub, mul, scal, sign, rat, to_float
D = json.load(open(__file__.rsplit('/', 1)[0] + '/pool.json'))
def el(e): return (F(e[0]), F(e[1]))
P = {c: ([el(u) for u in p[0]], el(p[1])) for c, p in zip(D['classes'], D['points'])}
def d2(a, b):
    (m1, s1), (m2, s2) = P[a], P[b]; acc = rat(0)
    for u, v in zip(m1, m2): d = sub(u, v); acc = add(acc, mul(d, d))
    ds = sub(s1, s2); return add(scal(F(1, 2), acc), mul(ds, ds))
def prism(a):
    m = P[a][0]; best = max(range(8), key=lambda j: to_float(m[j]))
    return [j for j in range(8) if sign(sub(m[j], m[best])) == 0]
out = {}
x, y = 'Pk6_012348', 'Mk5_45678'     # S = {0,1,2,3,4}, U = {4,5,6,7}: S∩U = {4}
dd = d2(x, y); out['twocap_pair'] = {'x': x, 'y': y, 'd2': [str(dd[0]), str(dd[1])], 'd2_float': to_float(dd),
    'prism_x': prism(x), 'prism_y': prism(y), 's_x': to_float(P[x][1]), 's_y': to_float(P[y][1])}
x2, y2 = 'Pk4_0123', 'Pk4_4567'
dd = d2(x2, y2); out['deep_pair'] = {'x': x2, 'y': y2, 'd2': [str(dd[0]), str(dd[1])], 'd2_float': to_float(dd),
    's': [to_float(P[x2][1]), to_float(P[y2][1])]}
print(json.dumps(out, indent=1))
