#!/usr/bin/env python3
"""Pilot P8 generator: append the leaf data (same leaf as P1Leaf) to P8Core.lean."""
import sys
from fractions import Fraction as Fr
sys.path.insert(0, __import__('os').path.dirname(__file__) + '/..')
from t4parse import read_cert_string, parse_trees, Leaf, Node, QF
ts = parse_trees(read_cert_string(sys.argv[1], 'certData'), 16)
def kq(x, isq):
    return '(KQ.q (%d) %d)' % (x, 2 ** 28 if isq else 1)
def cand(v):
    return '⟨' + ', '.join(kq(x, f) for x, f in zip(v, QF)) + '⟩'
def fr(x):
    x = Fr(x); return '(KQ.q (%d) %d)' % (x.numerator, x.denominator)
out = [open(sys.argv[2]).read()]
nleaf = int(sys.argv[3])
t = ts[14]; c = [Fr(0)] * 3; s = [Fr(1)] * 3
# collect leaves with boxes in preorder
leaves = []
def walk(t, c, s):
    if isinstance(t, Leaf):
        leaves.append((t, c, s)); return
    for left in (True, False):
        c2 = list(c); s2 = list(s)
        c2[t.ax] = c[t.ax] - s[t.ax] / 2 if left else c[t.ax] + s[t.ax] / 2
        s2[t.ax] = s[t.ax] / 2
        walk(t.l if left else t.r, c2, s2)
walk(ts[14], [Fr(0)] * 3, [Fr(1)] * 3)
for j, (lf, c, s) in enumerate(leaves[:nleaf]):
    out.append('#eval "MARK leaf%d"' % j)
    out.append('theorem leaf%d : leafOK T3c (KQ.q 1653 16384) false (ztQ false (KQ.q (-7) 32)) (zbQ false (KQ.q (-7) 32)) 3 (KQ.c (-1)) '
               '⟨%s, %s, %s⟩ ⟨%s, %s, %s⟩ %s %s = true := by decide +kernel' % ((j,) + tuple(fr(x) for x in c) + tuple(fr(x) for x in s) + (cand(lf.a), cand(lf.b))))
out.append('#eval "MARK end"')
out.append('end KT')
print('\n'.join(out))
