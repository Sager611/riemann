#!/usr/bin/env python3
"""symcert.py (agent crux3): EXACT certificate that every T_d-equivariant closed 5-cover (natural action: one invariant class,
four classes permuted like the contacts) of the regular four-contact outer body at r = 1/3 has a part of diameter >= T.
Body: Omega = B(0, 1/sqrt3) cap_i B(q_i, 1) cap {x4 <= 1/2}, q_i = (1/3) s_i, s_i in {(1,1,1),(1,-1,-1),(-1,1,-1),(-1,-1,1)} (x4 = 0).
G = the 24 signed permutation matrices of R^3 preserving {s_i} (acting on x1..x3, fixing x4); g q_i = q_pi_g(i).
Input: float representatives (beta5sym.py UNSAT core). They are rounded to integers X / Dn (Dn = 3*10^16, after a shrink by
1 - 1e-7), membership is checked in integer arithmetic, far triples (a <= b, g) with |x_a - g x_b|^2 >= T^2 are exact; the CNF
says: colour c_a in {0..4} for each representative and c_a != sigma_g(c_b) for every far triple, sigma_g fixes 0 and maps
1 + i -> 1 + pi_g(i). (An equivariant cover restricted to the orbit-closed set G.X — trivial stabilisers — is such a colouring.)
kissat (DRAT) + drat-trim.  Usage: symcert.py CORE.npy Tnum Tden OUTPREFIX [KISSAT DRATTRIM]"""
import os as _paths_os
from shutil import which as _paths_which
import itertools, json, subprocess, sys, time, numpy as np
core = np.load(sys.argv[1]); Tn, Td = int(sys.argv[2]), int(sys.argv[3]); OUT = sys.argv[4]
KIS = sys.argv[5] if len(sys.argv) > 5 else (_paths_os.environ.get('KISSAT', _paths_which('kissat') or 'kissat'))
DT = sys.argv[6] if len(sys.argv) > 6 else (_paths_os.environ.get('DRAT_TRIM', _paths_which('drat-trim') or 'drat-trim'))
t0 = time.time()
S = [(1, 1, 1), (1, -1, -1), (-1, 1, -1), (-1, -1, 1)]
G = []                                                     # (matrix as list of (src index, sign) per row, pi)
for perm in itertools.permutations(range(3)):
    for sg in itertools.product((1, -1), repeat=3):
        img = [tuple(sg[k] * s[perm[k]] for k in range(3)) for s in S]
        if sorted(img) == sorted(S):
            G.append(((perm, sg), [S.index(v) for v in img]))
assert len(G) == 24
import os
if os.environ.get('GROUP', 'full') == 'trivial':          # plain beta5 certificate: no symmetry
    G = [g for g in G if g[0] == ((0, 1, 2), (1, 1, 1))]; assert len(G) == 1
def act(g, X):            # g on an integer 4-vector
    (perm, sg), _ = g
    return (sg[0] * X[perm[0]], sg[1] * X[perm[1]], sg[2] * X[perm[2]], X[3])
Dn = 3 * 10 ** 16
pts = []
for x in core:
    y = np.array(x, float) * (1 - 1e-7)
    X = tuple(int(round(float(v) * Dn)) for v in y)
    pts.append(X)
# exact membership (integers): 3|X|^2 <= Dn^2 ; |X - Dn q_i|^2 <= Dn^2 ; 2 X4 <= Dn
Q = [tuple(s[k] * Dn // 3 for k in range(3)) + (0,) for s in S]
def inside(X):
    if 3 * sum(v * v for v in X) > Dn * Dn: return False
    for q in Q:
        if sum((a - b) ** 2 for a, b in zip(X, q)) > Dn * Dn: return False
    return 2 * X[3] <= Dn
bad = [i for i, X in enumerate(pts) if not inside(X)]
assert not bad, ('points outside Omega', bad[:5])
# orbit closure stays inside (G permutes the contacts, fixes x4 and 0): checked anyway on a few
for g in G[:5]:
    assert all(inside(act(g, X)) for X in pts[:20])
n = len(pts); T2n, T2d = Tn * Tn, Td * Td
far = []
for a in range(n):
    Xa = pts[a]
    for b in range(a, n):
        Xb = pts[b]
        for gi, g in enumerate(G):
            if a == b and len(G) == 1: continue
            gXb = act(g, Xb)
            d2 = sum((u - v) ** 2 for u, v in zip(Xa, gXb))
            if d2 * T2d >= T2n * Dn * Dn: far.append((a, b, gi))
sig = [[0] + [1 + pi[i] for i in range(4)] for _, pi in G]
siginv = [[s.index(c) for c in range(5)] for s in sig]
v = lambda a, c: 5 * a + c + 1
clauses = [[v(a, c) for c in range(5)] for a in range(n)]
seen = set()
for a, b, gi in far:
    for c in range(5):
        cb = siginv[gi][c]
        cl = (v(a, c), v(b, cb)) if (a != b or c != cb) else (v(a, c),)
        key = tuple(sorted(cl))
        if key not in seen: seen.add(key); clauses.append([-l for l in key])
cnf = OUT + '.cnf'; drat = OUT + '.drat'
with open(cnf, 'w') as f:
    f.write('p cnf %d %d\n' % (5 * n, len(clauses)))
    for cl in clauses: f.write(' '.join(map(str, cl)) + ' 0\n')
rk = subprocess.run([KIS, '-q', cnf, drat, '--no-binary'], capture_output=True, text=True).returncode
dt = subprocess.run([DT, cnf, drat], capture_output=True, text=True).stdout
verdict = 's VERIFIED' if 's VERIFIED' in dt else ('s NOT VERIFIED' if 'NOT VERIFIED' in dt else dt[-300:])
res = {'claim': ('every T_d-equivariant closed 5-cover (natural action) of ' if len(G) == 24 else 'every closed 5-cover of ') + 'Omega_4(regular, r = 1/3, x4 <= 1/2) has a part of diameter >= T',
       'group_order': len(G),
       'T': '%d/%d' % (Tn, Td), 'Dn': Dn, 'n_reps': n, 'orbit_points': 24 * n, 'far_triples': len(far), 'clauses': len(clauses),
       'kissat_rc': rk, 'drat_trim': verdict, 'sec': round(time.time() - t0, 1), 'points': [list(X) for X in pts]}
json.dump(res, open(OUT + '.json', 'w'))
print(json.dumps({k: res[k] for k in res if k != 'points'}), flush=True)
