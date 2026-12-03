#!/usr/bin/env python3
"""Pilot P11 (agent kern): KT4Core kernel timing on T4 and T4h' leaves/subtrees."""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)) + '/..')
from fractions import Fraction as Fr
from t4parse import read_cert_string, parse_trees, Leaf, Node
import kemit2 as K
from kemit2 import cand, tree, tmat, kq_frac, T3C, T3H
mode = sys.argv[1]
L = ['import KT4Core2', 'set_option Elab.async false', 'set_option maxRecDepth 100000', 'set_option profiler true',
     'set_option profiler.threshold 1', 'namespace Kern2.T4', 'noncomputable def T3c : TMat := ' + tmat(T3C),
     'noncomputable def T3h : TMat := ' + tmat(T3H)]
def first_leaf(t):
    c = [Fr(0)] * 3; s = [Fr(1)] * 3
    while isinstance(t, Node):
        c[t.ax] -= s[t.ax] / 2; s[t.ax] /= 2; t = t.l
    return t, c, s
def v3(c): return '⟨' + ', '.join('(' + kq_frac(x) + ')' for x in c) + '⟩'
def thm(name, stmt):
    L.append('#eval "MARK %s"' % name)
    L.append('theorem %s : %s := by decide +kernel' % (name, stmt))
if mode == 't4':
    ts = parse_trees(read_cert_string('../../lean6/T4Cell_0369.lean', 'certData'), 16)
    D, C = '(KQ.mk1 1653 0 14)', '(KQ.mk1 0 7 5)'
    lf, c, s = first_leaf(ts[14])
    thm('t4leaf', 'leafOK T3c %s false (ztQ false %s) (zbQ false %s) (facetK 6) (facetS 6) %s %s %s %s = true' % (D, C, C, v3(c), v3(s), cand(lf.a), cand(lf.b)))
    L.append('noncomputable def tr14 : CTree := ' + tree(ts[14]))
    thm('t4tree14', 'treeOK T3c %s false (ztQ false %s) (zbQ false %s) (facetK 6) (facetS 6) root0 root1 tr14 = true' % (D, C, C))
elif mode == 't4h':
    ts = parse_trees(read_cert_string('../../lean7/lk/mods/L7T4hC_P10.lean', 'certData_P10'), 16)
    D, h0, h1, C = '(KQ.mk1 529 0 13)', '(KQ.mk1 1 0 4)', '(KQ.mk1 9 0 7)', '(KQ.mk1 0 13 6)'
    lf, c, s = first_leaf(ts[0])
    thm('t4hleaf', 'leafOKh T3h %s %s %s true (ztQ true %s) (zbQ true %s) (facetK 0) (facetS 0) %s %s %s %s = true' % (D, h0, h1, C, C, v3(c), v3(s), cand(lf.a), cand(lf.b)))
    # a subtree: descend left until a node with <= 16 leaves
    from t4parse import leaves
    t = ts[0]; c = [Fr(0)] * 3; s = [Fr(1)] * 3
    while leaves(t) > 16:
        c[t.ax] -= s[t.ax] / 2; s[t.ax] /= 2; t = t.l
    L.append('noncomputable def sub16 : CTree := ' + tree(t))
    thm('t4hsub%d' % leaves(t), 'treeOKh T3h %s %s %s true (ztQ true %s) (zbQ true %s) (facetK 0) (facetS 0) %s %s sub16 = true' % (D, h0, h1, C, C, v3(c), v3(s)))
L.append('#eval "MARK end"')
L.append('end Kern2.T4')
print('\n'.join(L))
