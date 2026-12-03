#!/usr/bin/env python3
"""Generate kernel-checked modules for lean4's P7Pow certificate (agent kern); same layout as gen_t4.py.
Usage: gen_p7.py SRC OUT [CH] [PERMOD]   (SRC = P7Pow_3795.lean or lean7's L7Pow.lean)"""
import os, sys
from fractions import Fraction as Fr
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from t4parse import read_cert_string

class Leaf:
    __slots__ = ('m',)
    def __init__(self, m): self.m = m
class Node:
    __slots__ = ('ax', 'l', 'r')
    def __init__(self, ax, l, r): self.ax, self.l, self.r = ax, l, r

def parse(s, ntrees=8):
    toks = s.split(); pos = 0
    def tree():
        nonlocal pos
        t = toks[pos]
        if t == 'N':
            ax = int(toks[pos + 1]); pos += 2
            assert 0 <= ax < 3
            l = tree(); r = tree()
            return Node(ax, l, r)
        assert t == 'L', t
        vals = [int(x) for x in toks[pos + 1: pos + 19]]
        assert len(vals) == 18
        pos += 19
        return Leaf(vals)
    sys.setrecursionlimit(100000)
    out = [tree() for _ in range(ntrees)]
    assert pos == len(toks)
    return out

def nleaves(t):
    st = [t]; n = 0
    while st:
        x = st.pop()
        if isinstance(x, Leaf): n += 1
        else: st += [x.l, x.r]
    return n

def kq(x):
    """KQ literal for a rational x = p / (2^e q), q odd."""
    x = Fr(x)
    p, d = x.numerator, x.denominator
    e = 0
    while d % 2 == 0:
        d //= 2; e += 1
    if d == 1:
        if e == 0:
            return 'KQ.nat %d' % p if p >= 0 else 'KQ.negNat %d' % (-p)
        return 'KQ.mk1 %d %d %d' % (max(p, 0), max(-p, 0), e)
    return 'mkq %d %d %d %d' % (max(p, 0), max(-p, 0), e, d - 1)

def v4(vals):
    return '⟨' + ', '.join('(' + kq(Fr(v, 2 ** 24)) + ')' for v in vals) + '⟩'

def mult(m):
    return '⟨%s, %s, (%s), %s, %s, (%s)⟩' % (v4(m[0:4]), v4(m[4:8]), kq(Fr(m[8], 2 ** 24)), v4(m[9:13]), v4(m[13:17]),
                                           kq(Fr(m[17], 2 ** 24)))

def tree(t):
    if isinstance(t, Leaf):
        return '(.leaf %s)' % mult(t.m)
    return '(.node %d %s %s)' % (t.ax, tree(t.l), tree(t.r))

def main():
    src, out = sys.argv[1:3]
    CH = int(sys.argv[3]) if len(sys.argv) > 3 else 16
    PERMOD = int(sys.argv[4]) if len(sys.argv) > 4 else 320
    name = 'P7'
    ts = parse(read_cert_string(src, 'certDataP'))
    os.makedirs(out, exist_ok=True)
    dry = os.environ.get('KERN_DRY') == '1'
    pl = ['import KP7Core', '', '/-! Parameters of the P7Pow certificate (agent kern, gen_p7.py). -/', '',
          'namespace Kern.P7.P_P7', 'open Kern Kern.P7', '',
          'noncomputable def beta : KQ := ' + kq(Fr(1, 4)), 'noncomputable def D : KQ := ' + kq(Fr(205, 277)),
          'noncomputable def eta : KQ := ' + kq(Fr(1, 2 ** 24)),
          'noncomputable def Vs : List (M4 × V4) := vertListP beta D', '', 'end Kern.P7.P_P7', '']
    open(os.path.join(out, 'KP_P7.lean'), 'w').write('\n'.join(pl))
    chunks, nodes, roots = [], [], []
    def stmt(f, cterm, sterm, tname):
        return 'treeOKP P_P7.Vs P_P7.eta (mkFacet (facetK %d) (facetS %d)) %s %s %s = true' % (f, f, cterm, sterm, tname)
    def walk(t, f, path, cterm, sterm):
        tid = '%s_%d_%s' % (name, f, path or 'r')
        if isinstance(t, Leaf) or nleaves(t) <= CH:
            chunks.append((tid, stmt(f, cterm, sterm, 'd_' + tid), tree(t), nleaves(t)))
            return 'd_' + tid, 'ok_' + tid
        ax = t.ax
        ln, lo = walk(t.l, f, path + '0', '(cL %d %s %s)' % (ax, cterm, sterm), '(sH %d %s)' % (ax, sterm))
        rn, ro = walk(t.r, f, path + '1', '(cR %d %s %s)' % (ax, cterm, sterm), '(sH %d %s)' % (ax, sterm))
        nodes.append((tid, stmt(f, cterm, sterm, 'd_' + tid), '.node %d %s %s' % (ax, ln, rn), 'treeOKP_node %s %s' % (lo, ro)))
        return 'd_' + tid, 'ok_' + tid
    for f, t in enumerate(ts):
        roots.append(walk(t, f, '', 'root0', 'root1'))
    mods, cur, cl = [], [], 0
    def flush():
        nonlocal cur, cl
        if not cur: return
        mn = 'KC_%s_%d' % (name, len(mods))
        L = ['import KP_P7', '', 'set_option maxRecDepth 100000', '', 'namespace Kern.P7', 'open Kern', '']
        for tid, st, data, nl in cur:
            L.append('noncomputable def d_%s : CTreeP :=\n  %s' % (tid, data))
            L.append('theorem ok_%s : %s := by %s' % (tid, st, 'sorry' if dry else 'decide +kernel'))
            L.append('')
        L += ['end Kern.P7', '']
        open(os.path.join(out, mn + '.lean'), 'w').write('\n'.join(L))
        mods.append(mn); cur = []; cl = 0
    for ch in chunks:
        cur.append(ch); cl += ch[3]
        if cl >= PERMOD: flush()
    flush()
    A = ['import KP_P7'] + ['import ' + m for m in mods] + ['', 'set_option maxRecDepth 100000', '', 'namespace Kern.P7', 'open Kern', '']
    for tid, st, df, pf in nodes:
        A.append('noncomputable def d_%s : CTreeP := %s' % (tid, df))
        A.append('theorem ok_%s : %s := %s' % (tid, st, pf))
    A += ['', 'noncomputable def tsK_P7 (f : Fin 8) : CTreeP :=', '  match f.val with']
    for f, (dn, okn) in enumerate(roots):
        A.append('  | %d => %s' % (f, dn))
    A.append('  | _ => %s' % roots[0][0])
    A += ['', 'theorem tsK_P7_ok : ∀ f : Fin 8, treeOKP P_P7.Vs P_P7.eta (mkFacet (facetK f) (facetS f)) root0 root1 (tsK_P7 f) = true']
    for f, (dn, okn) in enumerate(roots):
        A.append('  | ⟨%d, _⟩ => %s' % (f, okn))
    A.append('  | ⟨n + 8, h⟩ => absurd h (by omega)')
    A += ['', 'end Kern.P7', '']
    open(os.path.join(out, 'KA_P7.lean'), 'w').write('\n'.join(A))
    open(os.path.join(out, 'KMODS_P7.txt'), 'w').write('\n'.join(['KP_P7'] + mods + ['KA_P7']) + '\n')
    print('P7 chunks', len(chunks), 'nodes', len(nodes), 'modules', len(mods), 'leaves', sum(nleaves(t) for t in ts))

if __name__ == '__main__':
    main()
