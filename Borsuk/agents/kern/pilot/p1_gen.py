#!/usr/bin/env python3
"""Pilot P1 (agent kern): kernel evaluation of lean6's T4 checker on small pieces of the T4 certificate."""
import sys
from fractions import Fraction as Fr
sys.path.insert(0, __import__('os').path.dirname(__file__) + '/..')
from t4parse import read_cert_string, parse_trees, Leaf, Node, QF

DEN = 2 ** 28

def q(x, isq):
    if x == 0: return '0'
    if not isq: return '(%d : ℚ)' % x
    return '(%d / %d : ℚ)' % (x, DEN)

def cand(v):
    return '⟨' + ', '.join(q(x, f) for x, f in zip(v, QF)) + '⟩'

def tree(t):
    if isinstance(t, Leaf):
        return '(.leaf ' + cand(t.a) + ' ' + cand(t.b) + ')'
    return '(.node %d %s %s)' % (t.ax, tree(t.l), tree(t.r))

def fr(x):
    x = Fr(x)
    if x.denominator == 1: return '(%d : ℚ)' % x.numerator
    return '(%d / %d : ℚ)' % (x.numerator, x.denominator)

ts = parse_trees(read_cert_string(sys.argv[1], 'certData'), 16)
mode = sys.argv[2]
out = ['import L7T4', 'open T4Red T4Red.L6 T4Chk', 'set_option maxRecDepth 100000', 'set_option profiler true',
       'set_option profiler.threshold 50', 'namespace KernPilot']
if mode == 'leaf':
    # first leaf of tree 14 (cap cell, facet 6): follow left children
    t = ts[14]; c = [Fr(0)] * 3; s = [Fr(1)] * 3
    while isinstance(t, Node):
        c[t.ax] -= s[t.ax] / 2; s[t.ax] /= 2; t = t.l
    out.append('def la : Cand := ' + cand(t.a))
    out.append('def lb : Cand := ' + cand(t.b))
    out.append('def lc : V3 := ⟨%s, %s, %s⟩' % tuple(fr(x) for x in c))
    out.append('def ls : V3 := ⟨%s, %s, %s⟩' % tuple(fr(x) for x in s))
    out.append('theorem leaf_ok : leafOK T3c (1653 / 16384) false (ztQ false (-7 / 32)) (zbQ false (-7 / 32)) '
               '(facetK 6) (facetS 6) lc ls la lb = true := by decide +kernel')
elif mode == 'tree14':
    out.append('def tr14 : CTree := ' + tree(ts[14]))
    out.append('theorem tree14_ok : treeOK T3c (1653 / 16384) false (ztQ false (-7 / 32)) (zbQ false (-7 / 32)) '
               '(facetK 6) (facetS 6) ⟨0, 0, 0⟩ ⟨1, 1, 1⟩ tr14 = true := by decide +kernel')
out.append('end KernPilot')
out.append('#print axioms KernPilot.' + ('leaf_ok' if mode == 'leaf' else 'tree14_ok'))
print('\n'.join(out))
