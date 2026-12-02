#!/usr/bin/env python3
"""Parse T4-format certificates (lean6 T4Cell_0369.lean / lean7 L7T4hC_P*.lean) into trees (agent kern)."""
import re, sys
from fractions import Fraction as Fr

def read_cert_string(path, name):
    with open(path) as f:
        for line in f:
            if line.startswith('def ' + name + ' : String := "'):
                s = line.split(':= "', 1)[1]
                return s[:s.rindex('"')]
    raise SystemExit('cert string not found: ' + name)

class Leaf:
    __slots__ = ('a', 'b')
    def __init__(self, a, b): self.a, self.b = a, b

class Node:
    __slots__ = ('ax', 'l', 'r')
    def __init__(self, ax, l, r): self.ax, self.l, self.r = ax, l, r

def parse_trees(s, ntrees, cand_len=15):
    toks = s.split()
    pos = 0
    def tree():
        nonlocal pos
        t = toks[pos]
        if t == 'N':
            ax = int(toks[pos + 1]); pos += 2
            assert 0 <= ax < 3
            l = tree(); r = tree()
            return Node(ax, l, r)
        assert t == 'L', t
        vals = [int(x) for x in toks[pos + 1: pos + 1 + 2 * cand_len]]
        assert len(vals) == 2 * cand_len
        pos += 1 + 2 * cand_len
        return Leaf(vals[:cand_len], vals[cand_len:])
    sys.setrecursionlimit(100000)
    out = [tree() for _ in range(ntrees)]
    assert pos == len(toks), (pos, len(toks))
    return out

def leaves(t):
    st = [t]; n = 0
    while st:
        x = st.pop()
        if isinstance(x, Leaf): n += 1
        else: st += [x.l, x.r]
    return n

def depth(t):
    if isinstance(t, Leaf): return 0
    return 1 + max(depth(t.l), depth(t.r))

# Cand fields: t0..t4 toQ, f0 toF, k0 toQ, f1 toF, k1 toQ, f2 toF, k2 toQ, ft toF, kt toQ, fb toF, kb toQ
QF = [True]*5 + [False, True, False, True, False, True, False, True, False, True]

def cand_vals(v, den=2**28):
    return [Fr(x, den) if q else Fr(x) for x, q in zip(v, QF)]

def child_box(ax, c, s, left):
    c = list(c); s = list(s)
    c[ax] = c[ax] - s[ax] / 2 if left else c[ax] + s[ax] / 2
    s[ax] = s[ax] / 2
    return c, s

if __name__ == '__main__':
    path, name, nt = sys.argv[1], sys.argv[2], int(sys.argv[3])
    ts = parse_trees(read_cert_string(path, name), nt)
    print('trees', len(ts), 'leaves', [leaves(t) for t in ts], 'total', sum(leaves(t) for t in ts))
    print('depths', [depth(t) for t in ts])
