#!/usr/bin/env python3
"""symcert_check.py (agent crux3): independent re-check of symcert.py's certificate from its JSON alone (Fractions, group
rebuilt by brute force over integer matrices, different variable numbering), then kissat (DRAT) + drat-trim.
Usage: symcert_check.py CERT.json [KISSAT DRATTRIM]"""
import os as _paths_os
from shutil import which as _paths_which
import itertools, json, subprocess, sys, time
from fractions import Fraction as Fr
t0 = time.time(); C = json.load(open(sys.argv[1]))
KIS = sys.argv[2] if len(sys.argv) > 2 else (_paths_os.environ.get('KISSAT', _paths_which('kissat') or 'kissat'))
DT = sys.argv[3] if len(sys.argv) > 3 else (_paths_os.environ.get('DRAT_TRIM', _paths_which('drat-trim') or 'drat-trim'))
Dn = int(C['Dn']); Tn, Td = map(int, C['T'].split('/')); T2 = Fr(Tn * Tn, Td * Td)
P = [[Fr(v, Dn) for v in X] for X in C['points']]; n = len(P)
r = Fr(1, 3); q = [[Fr(a, 3), Fr(b, 3), Fr(c, 3), Fr(0)] for a, b, c in [(1, 1, 1), (1, -1, -1), (-1, 1, -1), (-1, -1, 1)]]
d2 = lambda x, y: sum((a - b) * (a - b) for a, b in zip(x, y))
for x in P:
    assert sum(a * a for a in x) <= r and all(d2(x, qq) <= 1 for qq in q) and x[3] <= Fr(1, 2), 'point outside Omega'
mats = []
for M in itertools.product((-1, 0, 1), repeat=9):
    A = [M[0:3], M[3:6], M[6:9]]
    if any(sum(A[i][k] * A[j][k] for k in range(3)) != (1 if i == j else 0) for i in range(3) for j in range(3)): continue
    img = [[sum(A[i][k] * qq[k] for k in range(3)) for i in range(3)] for qq in q]
    idx = []
    for v in img:
        m = [j for j, qq in enumerate(q) if qq[:3] == v]
        if not m: break
        idx.append(m[0])
    if len(idx) == 4: mats.append((A, idx))
assert len(mats) == 24, len(mats)
def act(A, x): return [sum(A[i][k] * x[k] for k in range(3)) for i in range(3)] + [x[3]]
# variable numbering: v(a, c) = c * n + a + 1  (colour 0 invariant, colour 1 + i <-> contact i)
v = lambda a, c: c * n + a + 1
cls = set(); nfar = 0
for a in range(n):
    for b in range(a, n):
        for A, pi in mats:
            if d2(P[a], act(A, P[b])) >= T2:
                nfar += 1
                sig = [0] + [1 + pi[i] for i in range(4)]
                for cb in range(5):          # forbid c_a = sig(c_b)
                    ca = sig[cb]
                    cls.add(tuple(sorted({-v(a, ca), -v(b, cb)})))
clauses = [tuple(v(a, c) for c in range(5)) for a in range(n)] + sorted(cls)
cnf = sys.argv[1].replace('.json', '_check.cnf'); drat = cnf.replace('.cnf', '.drat')
with open(cnf, 'w') as f:
    f.write('p cnf %d %d\n' % (5 * n, len(clauses)))
    for cl in clauses: f.write(' '.join(map(str, cl)) + ' 0\n')
rk = subprocess.run([KIS, '-q', cnf, drat, '--no-binary'], capture_output=True, text=True).returncode
dt = subprocess.run([DT, cnf, drat], capture_output=True, text=True).stdout
verdict = 's VERIFIED' if 's VERIFIED' in dt else ('s NOT VERIFIED' if 'NOT VERIFIED' in dt else dt[-200:])
print(json.dumps({'n': n, 'far_triples': nfar, 'clauses': len(clauses), 'kissat_rc': rk, 'drat_trim': verdict, 'T': C['T'], 'sec': round(time.time() - t0, 1)}))
