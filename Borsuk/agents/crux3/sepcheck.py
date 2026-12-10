#!/usr/bin/env python3
"""sepcheck.py (agent crux3): independent re-check of a sepcert.py certificate.  Recomputes, in Fractions (a different code path), the
pool (band points / Dn plus the four contacts (±1/3, ±1/3, ±1/3, 0); points kept iff |p|² < 1/3 and |p − q_i|² ≤ 1 for all contacts),
the incompatible pairs (|p_i − p_j|² > 1), the far pairs (t² ≤ |p_i − p_j|² ≤ 1), the closed-cone memberships for the saved rational
fans, and the CNF text; compares its sha256 with the certificate's and re-runs drat-trim on the certificate's DRAT file.
Usage: sepcheck.py BAND.json CERTPREFIX"""
import os as _paths_os
from shutil import which as _paths_which
import sys, json, hashlib, subprocess
from fractions import Fraction as Fr
J = json.load(open(sys.argv[1])); C = json.load(open(sys.argv[2] + '.json')); FJ = json.load(open(sys.argv[2] + '_fans.json'))
Dn = Fr(J['Dn']); t = Fr(C['t']); third = Fr(1, 3)
Q = [[third, third, third, Fr(0)], [third, -third, -third, Fr(0)], [-third, third, -third, Fr(0)], [-third, -third, third, Fr(0)]]
raw = [[Fr(int(c)) / Dn for c in p] for p in J['points']]
d2 = lambda u, v: sum((a - b) ** 2 for a, b in zip(u, v))
cand = [p for p in raw if p not in Q]
P = Q + [p for p in cand if sum(a * a for a in p) < third and all(d2(p, q) <= 1 for q in Q)]; n = len(P)
inc = []; far = []
for i in range(n):
    for j in range(i + 1, n):
        d = d2(P[i], P[j])
        if d > 1: inc.append((i, j))
        elif d >= t * t: far.append((i, j))
fans = [[[Fr(c_, 10 ** 9) for c_ in v] for v in V] for V in FJ['fans_rational_directions_den_1e9']]
lines = []
x = lambda i: i + 1; y = lambda p: n + 1 + p
cl = [[x(i)] for i in range(4)] + [[-x(i), -x(j)] for i, j in inc]
for p, (i, j) in enumerate(far): cl += [[-y(p), x(i)], [-y(p), x(j)]]
for V in fans:
    S = [[sum(a * b for a, b in zip(p, v)) for v in V] for p in P]
    memb = [set(k for k in range(5) if S[i][k] == max(S[i])) for i in range(n)]
    blk = [p for p, (i, j) in enumerate(far) if memb[i] & memb[j]]
    cl.append([y(p) for p in blk] if blk else [-x(0)])
txt = 'p cnf %d %d\n' % (n + len(far), len(cl)) + ''.join(' '.join(map(str, c_)) + ' 0\n' for c_ in cl)
h = hashlib.sha256(txt.encode()).hexdigest()
open(sys.argv[2] + '_chk.cnf', 'w').write(txt)
dt = subprocess.run([(_paths_os.environ.get('DRAT_TRIM', _paths_which('drat-trim') or 'drat-trim')), sys.argv[2] + '_chk.cnf', sys.argv[2] + '.drat'], capture_output=True, text=True).stdout
print(json.dumps({'pool': n, 'far': len(far), 'inc': len(inc), 'sha256_match': h == C['cnf_sha256'], 'drat_trim_on_regenerated_cnf': 's VERIFIED' if 's VERIFIED' in dt else dt[-300:],
                  'CERTIFIED': h == C['cnf_sha256'] and 's VERIFIED' in dt}), flush=True)
