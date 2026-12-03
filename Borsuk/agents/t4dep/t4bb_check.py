"""t4bb_check.py (agent t4dep): INDEPENDENT exact check of a t4bb.py certificate (Fractions only; no numerics).
Checks: (1) the 24 root boxes cover the reduced parameter domain C ∈ ℝ, 0 = w0 >= w1, w2, w3 (each w_k in [-inf, -M] ∪ [-M, 0]);
(2) every split node's children are the two halves of its box; (3) every skipped leaf misses {0 >= w1 >= w2 >= w3};
(4) every witness leaf: x, y ∈ Omega exactly, |x - y|² >= 1, both strictly inside part k for every parameter of the box.
Usage: t4bb_check.py CERT.json"""
import sys, json
from fractions import Fraction as Fr
D = json.load(open(sys.argv[1])); an, ad = D['a']; a = Fr(an, ad); r = 3 * a * a; INF = float('inf')
SG = [(1, 1, 1), (1, -1, -1), (-1, 1, -1), (-1, -1, 1)]
Q = [tuple(a * s for s in sg) + (Fr(0),) for sg in SG]
def check(c, msg):
    if not c: print('T4BB CHECK FAIL:', msg); sys.exit(2)
def F(v): return v if v in (INF, -INF) else Fr(v)
def in_omega(p):
    return sum(x * x for x in p) <= r and all(sum((x - y) ** 2 for x, y in zip(p, q)) <= 1 for q in Q) and p[3] <= Fr(1, 2)
def strict(k, box, p):
    (C0, C1) = box[0]; w = [(Fr(0), Fr(0))] + [tuple(b) for b in box[1:]]
    if k == 0: return C0 != -INF and p[3] < F(C0)
    i = k - 1
    if C1 == INF or not p[3] > F(C1): return False
    for j in range(4):
        if j == i: continue
        hi_j, lo_i = w[j][1], w[i][0]
        if hi_j == INF or lo_i == -INF: return False
        if not sum(x * (y - z) for x, y, z in zip(p, Q[i], Q[j])) > F(hi_j) - F(lo_i): return False
    return True
nleaf = 0; nskip = 0
def walk(node):
    global nleaf, nskip
    box = node['box']
    if 'children' in node:
        d = node['split']; m = node['mid']; lo, hi = box[d]
        check(lo != -INF and hi != INF and F(lo) < F(m) < F(hi), 'split point')
        c1, c2 = node['children']
        for c, (l2, h2) in ((c1, (lo, m)), (c2, (m, hi))):
            exp = [list(x) for x in box]; exp[d] = [l2, h2]
            check(c['box'] == exp, 'children boxes')
            walk(c)
    elif 'skip' in node:
        (l1, h1), (l2, h2), (l3, h3) = box[1:]
        check(not (F(h1) >= F(l2) and F(h2) >= F(l3) and F(l1) <= 0), 'skipped box meets the sorted region'); nskip += 1
    else:
        check('part' in node, 'leaf without witness (fail leaf)')
        k = node['part']; x = tuple(Fr(v) for v in node['x']); y = tuple(Fr(v) for v in node['y'])
        check(in_omega(x) and in_omega(y), 'witness not in Omega')
        check(sum((u - v) ** 2 for u, v in zip(x, y)) >= 1, 'witness distance < 1')
        check(strict(k, box, x) and strict(k, box, y), 'witness not strictly inside the robust part')
        nleaf += 1
roots = D['roots']; M = D['M']; Rf = D['Rf']
Cints = [(-INF, Rf * -1), (-Rf, 0.5), (0.5, INF)]
exp_roots = [[list(Ci), list(w1), list(w2), list(w3)] for Ci in Cints for w1 in ((-INF, -M), (-M, 0.0)) for w2 in ((-INF, -M), (-M, 0.0))
             for w3 in ((-INF, -M), (-M, 0.0))]
check(sorted(map(str, [rt['box'] for rt in roots])) == sorted(map(str, exp_roots)), 'root boxes')
check(Cints[0][1] == Cints[1][0] and Cints[1][1] == Cints[2][0], 'C intervals contiguous')
for rt in roots: walk(rt)
print('T4BB CHECK OK: a = %d/%d, r = %s ≈ %.6f, witness leaves %d, skipped (unsorted) %d' % (an, ad, r, float(r), nleaf, nskip))
