"""cover_check.py (agent t4dep): EXACT check of the configuration cover of a band run (BAND.md (c)).
For each canonical cone index ci = 0..29: the root simplex (tag c<ci>) has vertex 0 = origin and outer vertices v_i = rho_i f_i on the
rays of the Kuhn vertices f_0 = e23, f_i = (e23 + e_pi5 + ... )/(1+i) of the ordering pi (rays checked exactly: equal nonzero entries
on the right support, rho_i > 0); the 30 orderings are exactly those with 02 last among the side edges; every non-leaf node has two
children obtained by replacing the endpoints i resp. j of one outer edge by its exact midpoint; every leaf is certified (its t4pd input
file lists exactly the node's vertices and its output ends with ALL OK and the cone check for r1).
Usage: cover_check.py BANDDIR r1   (reads BANDDIR/band_<ci>.jsonl, <tag>.in, <tag>.out and exact_<tag>.log; r1 as a decimal string;
the cone check F/4 < r1 is recomputed exactly here, and every leaf needs its exact_check log with the same r1 string)"""
import sys, os, json, itertools
from fractions import Fraction as Fr
D = sys.argv[1]; r1 = sys.argv[2]
def check(c, msg):
    if not c: print('COVER CHECK FAIL:', msg); sys.exit(2)
IDX = {'01': 0, '02': 1, '03': 2, '12': 3, '13': 4, '23': 5}
others = ['01', '02', '03', '12', '13']; perms = []
for perm in itertools.permutations(others):
    side = [e for e in perm if e in ('02', '03', '12', '13')]
    if side[-1] == '02': perms.append(perm)
check(len(perms) == 30, 'number of orderings')
def F(x): return Fr(float.fromhex(x)) if isinstance(x, str) else Fr(x)
def read_in(path):
    t = open(path).read().split(); nv = int(t[4]); return [[Fr(float.fromhex(x)) for x in t[5 + 6 * v:11 + 6 * v]] for v in range(nv)]
R1 = Fr(r1)
def F4exact(s):
    PR = [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)]; q = [[Fr(0)] * 4 for _ in range(4)]
    for p, (a, b) in enumerate(PR): q[a][b] = q[b][a] = 1 - s[p]
    E = [[q[0][j + 1] if j == k else (q[0][j + 1] + q[0][k + 1] - q[j + 1][k + 1]) / 2 for k in range(3)] for j in range(3)]
    A = [[E[1][1] * E[2][2] - E[1][2] * E[2][1], E[0][2] * E[2][1] - E[0][1] * E[2][2], E[0][1] * E[1][2] - E[0][2] * E[1][1]], None, None]
    A[1] = [A[0][1], E[0][0] * E[2][2] - E[0][2] * E[2][0], E[0][2] * E[1][0] - E[0][0] * E[1][2]]
    A[2] = [A[0][2], A[1][2], E[0][0] * E[1][1] - E[0][1] * E[1][0]]
    det = E[0][0] * A[0][0] + E[0][1] * A[1][0] + E[0][2] * A[2][0]
    check(E[0][0] > 0 and E[0][0] * E[1][1] - E[0][1] ** 2 > 0 and det > 0, 'E not positive definite')
    eps = [E[j][j] for j in range(3)]
    return sum(eps[j] * A[j][k] * eps[k] for j in range(3) for k in range(3)) / det / 4
nleaves = 0
for ci, perm in enumerate(perms):
    path = os.path.join(D, 'band_%d.jsonl' % ci)
    if not os.path.exists(path):  # band0365 format (band.py): recompute from the .in file only (root certified at depth 0)
        check(False, 'missing %s' % path)
    recs = {}
    for l in open(path):
        r = json.loads(l); recs[r['tag']] = r
    root = 'c%02d' % ci; check(root in recs, 'root %s missing' % root)
    supp = [[IDX['23']]]
    for i, e in enumerate(reversed(perm)): supp.append(supp[-1] + [IDX[e]])
    def svs_of(tag):
        r = recs[tag]
        if 'svs' in r: return [[F(x) for x in s] for s in r['svs']]
        return read_in(os.path.join(D, tag + '.in'))
    S0 = svs_of(root); check(len(S0) == 7 and all(x == 0 for x in S0[0]), 'root origin')
    for i in range(6):
        v = S0[1 + i]; nz = [k for k in range(6) if v[k] != 0]
        check(sorted(nz) == sorted(supp[i]), 'ray support cone %d vertex %d' % (ci, i))
        check(len(set(v[k] for k in nz)) == 1 and v[nz[0]] > 0, 'ray direction cone %d vertex %d' % (ci, i))
    def walk(tag, S):
        global nleaves
        r = recs[tag]
        if r.get('ok'):
            check(read_in(os.path.join(D, tag + '.in')) == S, 'input vertices differ for %s' % tag)
            out = open(os.path.join(D, tag + '.out')).read().strip().splitlines()
            check(out[-1].startswith('ALL OK'), 'certificate %s not ALL OK' % tag)
            # exact cone check (independent of the C output): vertex 0 = origin, F/4 < r1 at the other vertices, E > 0
            check(all(x == 0 for x in S[0]), 'origin %s' % tag)
            for v in S[1:]: check(F4exact(v) < R1, 'F/4 >= r1 at a vertex of %s' % tag)
            ex = os.path.join(D, 'exact_' + tag + '.log')
            check(os.path.exists(ex), 'exact check log missing for %s' % tag)
            exl = open(ex).read().splitlines()
            check(any(l == 'cone check ok: r1 = %s' % r1 for l in exl), 'exact cone check line missing / r1 differs for %s' % tag)
            check(any(l.startswith('EXACT CHECK OK') for l in exl), 'exact check not OK for %s' % tag)
            nleaves += 1; return
        a, b = tag + 'a', tag + 'b'; check(a in recs and b in recs, 'uncertified leaf %s' % tag)
        Sa, Sb = svs_of(a), svs_of(b)
        diff_a = [k for k in range(7) if Sa[k] != S[k]]; diff_b = [k for k in range(7) if Sb[k] != S[k]]
        check(len(diff_a) == 1 and len(diff_b) == 1 and diff_a[0] != diff_b[0] and 0 not in diff_a + diff_b, 'split structure %s' % tag)
        i, j = diff_b[0], diff_a[0]
        m = [(S[i][k] + S[j][k]) / 2 for k in range(6)]
        check(Sa[j] == m and Sb[i] == m, 'midpoint %s' % tag)
        walk(a, Sa); walk(b, Sb)
    walk(root, S0)
print('COVER CHECK OK: 30 cones, certified leaves', nleaves, 'r1 =', r1)
