#!/usr/bin/env python3
"""k6check.py (agent crux3): independent exact re-check of cert/k6_exact.json (Fractions only).
Checks: contacts are (1/3)(+-1,+-1,+-1) even; every point x satisfies |x|^2 <= 1/3, |x - q_i| <= 1, x4 <= 1/2, |x - q_i|^2 >= 1/400;
all pairwise distances (contacts included) <= 1; listed edges have distance exactly 1; every point lies in its closed piece
(barycentric coordinates mu of (x1,x2,x3) w.r.t. the contacts: sign pattern, nearest-vertex order; x4 sign); the six pieces met by the
edges are pairwise joined (K6) and lie in six distinct coarse sign classes."""
import json, sys, itertools
from fractions import Fraction as Fr
J = json.load(open(sys.argv[1]))
assert len(J['contacts']) == 4 and all(len(row) == 4 for row in J['contacts']) and all(len(row) == 4 for row in J['points'])
assert len(J['piece_of_point']) == len(J['points'])
assert all(len(e) == 2 and all(isinstance(i, int) and 0 <= i < len(J['points']) for i in e) for e in J['edges'])
q = [[Fr(c) for c in row] for row in J['contacts']]; X = [[Fr(c) for c in row] for row in J['points']]
assert sorted(tuple(3 * c for c in row[:3]) for row in q) == sorted([(1, 1, 1), (1, -1, -1), (-1, 1, -1), (-1, -1, 1)]) and all(row[3] == 0 for row in q)
d2 = lambda a, b: sum((s - t) ** 2 for s, t in zip(a, b))
def mu(x):   # Sum mu_i = 1, Sum mu_i q_i = x[:3]; for this tetrahedron <y, s_k> = (4 mu_k - 1)/3 with s_k = 3 q_k, so mu_k = (1 + 9 <y, q_k>)/4
    return [(1 + 9 * sum(q[j][k] * x[k] for k in range(3))) / 4 for j in range(4)]
# sanity: mu reproduces x
for x in X:
    m = mu(x); assert sum(m) == 1 and all(sum(m[j] * q[j][k] for j in range(4)) == x[k] for k in range(3))
pts = q + X
assert all(sum(c * c for c in x) <= Fr(1, 3) and all(d2(x, c) <= 1 for c in q) and x[3] <= Fr(1, 2) for x in pts)
assert all(min(d2(x, c) for c in q) >= Fr(1, 400) for x in X)
assert all(d2(a, b) <= 1 for a, b in itertools.combinations(pts, 2))
assert all(d2(X[i], X[j]) == 1 for i, j in J['edges'])
# the unit graph of contacts + points is EXACTLY the listed edges, which are pairwise disjoint (15 disjoint unit pairs + 4 isolated contacts)
units = {frozenset((a, b)) for a, b in itertools.combinations(range(len(pts)), 2) if d2(pts[a], pts[b]) == 1}
assert units == {frozenset((i + 4, j + 4)) for i, j in J['edges']}
flat = [i for e in J['edges'] for i in e]; assert len(flat) == len(set(flat))
def piece_ok(name, x):
    h = 1 if name[-1] == '+' else -1; nm = name[:-1]; m = mu(x)
    if h * x[3] < 0: return False
    if nm[0] == 'F':
        i, j = int(nm[1]), int(nm[3])
        return m[i] <= 0 and all(m[k] >= 0 for k in range(4) if k != i) and all(m[j] >= m[l] for l in range(4) if l not in (i, j))
    if nm[0] == 'E':
        i, j, a = int(nm[1]), int(nm[2]), int(nm[4]); b = [k for k in range(4) if k not in (i, j, a)][0]
        return m[i] <= 0 and m[j] <= 0 and m[a] >= 0 and m[b] >= 0 and m[a] >= m[b]
    k = int(nm[1]); return all(v >= 0 for v in m) and all(m[k] >= m[j] for j in range(4))
assert all(piece_ok(J['piece_of_point'][k], X[k]) for k in range(len(X)))
# strictness: every non-contact point lies in exactly one class (all mu_i != 0, x4 != 0, no ties in the nearest-vertex order,
# strictly outside the caps), so any rule that colours classes assigns it the colour of that class
for x in X:
    m = mu(x); assert x[3] != 0 and all(v != 0 for v in m) and min(d2(x, c) for c in q) > Fr(1, 400)
    pos = [v for v in m if v > 0]; assert len(set(pos)) == len(pos)
pairs = set()
for i, j in J['edges']:
    a, b = J['piece_of_point'][i], J['piece_of_point'][j]; assert a != b; pairs.add(frozenset((a, b)))
P6 = sorted(set(J['piece_of_point']))
assert len(P6) == 6 and all(frozenset(p) in pairs for p in itertools.combinations(P6, 2))
coarse = lambda n: n[0] + (n[1] if n[0] == 'F' else n[1:3] if n[0] == 'E' else '') + n[-1]
assert len(set(coarse(n) for n in P6)) == 6
print('(strict: each point in exactly one class; unit graph = %d disjoint listed pairs + isolated contacts) CERTIFIED: exact' % len(J['edges']) + ' admissible crux4 set (4 contacts + %d rational points), diameter 1, whose refined and coarse sign-class quotients contain K6 on %s' % (len(X), P6))
