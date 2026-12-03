"""t4bb2_check.py (agent t4dep): INDEPENDENT exact check of a t4bb2.py certificate (literal T4 family fails at every regular
configuration q_i = a s_i, a ∈ [a_lo, a_hi], s_i = (±1,±1,±1,0) even signs; Fractions only).
Checks: root boxes = a-interval × (C ∈ (-inf,-0.6] ∪ [-0.6,0.5] ∪ [0.5,inf)) × (w_k ∈ [-inf,-M] ∪ [-M,0])³; split nodes halve their box;
skipped leaves miss {0 >= w1 >= w2 >= w3}; witness leaves: x, y ∈ Omega(a) for every a of the box (|x|² <= 3a_lo², |x - a s_i|² <= 1
at both a endpoints — convex in a), |x - y|² >= 1, strictly inside part k for every (a, C, w) of the box (linear in a: both endpoints).
Prints the certified exact a- and r-range.  Usage: t4bb2_check.py CERT.json"""
import sys, json
from fractions import Fraction as Fr
D = json.load(open(sys.argv[1])); INF = float('inf'); M = D['M']
SG = [(1, 1, 1), (1, -1, -1), (-1, 1, -1), (-1, -1, 1)]
Sv = [tuple(Fr(s) for s in sg) + (Fr(0),) for sg in SG]
def check(c, msg):
    if not c: print('T4BB2 CHECK FAIL:', msg); sys.exit(2)
def F(v): return v if v in (INF, -INF) else Fr(v)
def in_omega(p, box):
    a0, a1 = F(box[0][0]), F(box[0][1])
    if sum(x * x for x in p) > 3 * a0 * a0: return False
    for aa in (a0, a1):
        for s in Sv:
            if sum((x - aa * y) ** 2 for x, y in zip(p, s)) > 1: return False
    return p[3] <= Fr(1, 2)
def strict(k, box, p):
    a0, a1 = F(box[0][0]), F(box[0][1]); (C0, C1) = box[1]; w = [(0.0, 0.0)] + [tuple(b) for b in box[2:]]
    if k == 0: return C0 != -INF and p[3] < F(C0)
    i = k - 1
    if C1 == INF or not p[3] > F(C1): return False
    for j in range(4):
        if j == i: continue
        if w[j][1] == INF or w[i][0] == -INF: return False
        L = sum(x * (y - z) for x, y, z in zip(p, Sv[i], Sv[j])); rhs = F(w[j][1]) - F(w[i][0])
        if not (a0 * L > rhs and a1 * L > rhs): return False
    return True
nleaf = 0; nskip = 0
def walk(node):
    global nleaf, nskip
    box = node['box']
    if 'children' in node:
        d = node['split']; m = node['mid']; lo, hi = box[d]
        check(lo != -INF and hi != INF and F(lo) < F(m) < F(hi), 'split point')
        for c, (l2, h2) in zip(node['children'], ((lo, m), (m, hi))):
            exp = [list(x) for x in box]; exp[d] = [l2, h2]
            check(c['box'] == exp, 'children boxes'); walk(c)
    elif 'skip' in node:
        (l1, h1), (l2, h2), (l3, h3) = box[2:]
        check(not (F(h1) >= F(l2) and F(h2) >= F(l3) and F(l1) <= 0), 'skipped box meets the sorted region'); nskip += 1
    else:
        check('part' in node, 'fail leaf')
        k = node['part']; x = tuple(Fr(v) for v in node['x']); y = tuple(Fr(v) for v in node['y'])
        check(in_omega(x, box) and in_omega(y, box), 'witness not in Omega(a) for all a of the box')
        check(sum((u - v) ** 2 for u, v in zip(x, y)) >= 1, 'witness distance < 1')
        check(strict(k, box, x) and strict(k, box, y), 'witness not strictly inside')
        nleaf += 1
roots = D['roots']; ai = roots[0]['box'][0]
exp_roots = [[list(ai), list(Ci), list(w1), list(w2), list(w3)] for Ci in ((-INF, -0.6), (-0.6, 0.5), (0.5, INF))
             for w1 in ((-INF, -M), (-M, 0.0)) for w2 in ((-INF, -M), (-M, 0.0)) for w3 in ((-INF, -M), (-M, 0.0))]
check(sorted(map(str, [rt['box'] for rt in roots])) == sorted(map(str, exp_roots)), 'root boxes')
check(M > 0, 'M')
for rt in roots: walk(rt)
a0, a1 = Fr(ai[0]), Fr(ai[1])
print('T4BB2 CHECK OK: witness leaves %d, skipped %d; certified a ∈ [%s, %s] ≈ [%.8f, %.8f], r = 3a² ∈ [%.8f, %.8f]'
      % (nleaf, nskip, a0, a1, float(a0), float(a1), float(3 * a0 * a0), float(3 * a1 * a1)))
