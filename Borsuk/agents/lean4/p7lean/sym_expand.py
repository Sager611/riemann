"""Expand a facet-0 certificate (gen_cert.py with ONLY0=1) to all 8 facets by symmetry.
Facet f = 2k + (0 if v_k = +1 else 1).  (k, +): coordinate permutation pi with pi(0) = k, increasing on {1,2,3}
(free-coordinate order preserved; T = I - J/7 and the vertex set are invariant), multipliers permuted.
(k, -): mirror (direction d -> -d): children swapped at every node, sides swapped (nu+,th+) <-> (nu-,th-).
The Lean checker re-verifies every facet, so this is only a data-generation shortcut.
Usage: sym_expand.py IN OUT"""
import sys


LEAF = 16   # 18 for P7POWCERT (nu1 th1 t1 nu2 th2 t2)


def parse(toks, i):
    if toks[i] == 'N':
        ax = int(toks[i + 1])
        l, i = parse(toks, i + 2)
        r, i = parse(toks, i)
        return ('N', ax, l, r), i
    assert toks[i] == 'L'
    return ('L', [int(t) for t in toks[i + 1:i + 1 + LEAF]]), i + 1 + LEAF


def perm_for(k):
    rest = [j for j in range(4) if j != k]
    pi = [k] + rest          # pi[j] = image of coordinate j
    return pi


def transform(t, pi, mirror):
    if t[0] == 'N':
        l, r = transform(t[2], pi, mirror), transform(t[3], pi, mirror)
        return ('N', t[1], r, l) if mirror else ('N', t[1], l, r)
    xs = t[1]

    def perm(v):
        w = [0] * 4
        for j in range(4):
            w[pi[j]] = v[j]
        return w
    if LEAF == 16:
        s1 = perm(xs[0:4]) + perm(xs[4:8])
        s2 = perm(xs[8:12]) + perm(xs[12:16])
    else:
        s1 = perm(xs[0:4]) + perm(xs[4:8]) + [xs[8]]
        s2 = perm(xs[9:13]) + perm(xs[13:17]) + [xs[17]]
    return ('L', (s2 + s1) if mirror else (s1 + s2))


def emit(t, out):
    if t[0] == 'N':
        out.append('N %d' % t[1])
        emit(t[2], out)
        emit(t[3], out)
    else:
        out.append('L ' + ' '.join(str(x) for x in t[1]))


lines = open(sys.argv[1]).read().splitlines()
head = lines[0]
if head.startswith('P7POWCERT'):
    LEAF = 18
toks = ' '.join(lines[1:]).split()
t0, end = parse(toks, 0)
assert end == len(toks), 'expected exactly one facet tree'
out = []
for f in range(8):
    k, mirror = f // 2, f % 2 == 1
    emit(transform(t0, perm_for(k), mirror), out)
open(sys.argv[2], 'w').write(head + '\n' + '\n'.join(out) + '\n')
print('expanded', sum(1 for x in out if x.startswith('L')), 'leaves')
