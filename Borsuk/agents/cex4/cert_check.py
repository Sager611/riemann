#!/usr/bin/env python3
"""cex4: independent exact check of a beta_5 lower-bound certificate (JSON written by r5_cert.py / t3_cert.py).
Claim: Omega = B(0, sqrt r2) cap_i B(p_i, 1) (contacts p_i, centre 0) contains the listed points, and their far graph at
threshold T2 (pairs with squared distance >= T2) is not 5-colourable; hence every partition of Omega into 5 parts has a
part containing two points at distance >= sqrt(T2):  beta_5(Omega) >= sqrt(T2).
Checks (exact integer/rational arithmetic): |p_i|^2 = r2; |p_i - p_j|^2 <= 1; LO < r2 <= HI; weights w_i > 0, sum w_i = 1,
sum w_i p_i = 0 (the centre lies in the contact hull, so B(0, sqrt r2) is the smallest enclosing ball of the contacts);
every point in Omega; far graph; CNF; kissat (DRAT) + drat-trim 's VERIFIED'.
Usage: cert_check.py CERT.json LO HI [KISSAT DRATTRIM]   (LO, HI fractions, e.g. 3/8 48/125)"""
import os as _paths_os
from shutil import which as _paths_which
import sys, json, subprocess, time
from fractions import Fraction as Fr
from math import lcm
J = json.load(open(sys.argv[1])); LO, HI = Fr(sys.argv[2]), Fr(sys.argv[3])
KIS = sys.argv[4] if len(sys.argv) > 4 else (_paths_os.environ.get('KISSAT', _paths_which('kissat') or 'kissat'))
DT = sys.argv[5] if len(sys.argv) > 5 else (_paths_os.environ.get('DRAT_TRIM', _paths_which('drat-trim') or 'drat-trim'))
r2, T2 = Fr(J['r2']), Fr(J['T2']); P = [[Fr(x) for x in p] for p in J['contacts']]; W = [Fr(x) for x in J['weights']]
X = [[Fr(x) for x in p] for p in J['points']]; k = len(P); t0 = time.time()
d2 = lambda a, b: sum((x - y) ** 2 for x, y in zip(a, b))
assert all(sum(x * x for x in p) == r2 for p in P), 'contacts not on the sphere'
assert all(d2(P[i], P[j]) <= 1 for i in range(k) for j in range(i)), 'contact distance > 1'
assert LO < r2 <= HI, 'r2 outside the band'
assert len(W) == k and all(w > 0 for w in W) and sum(W) == 1 and all(sum(W[i] * P[i][c] for i in range(k)) == 0 for c in range(4)), 'weights'
def integral(p):                       # p = V / d with V integer, d > 0
    d = lcm(*[x.denominator for x in p]); return [int(x * d) for x in p], d
XI = [integral(p) for p in X]; PI = [integral(p) for p in P]
for V, d in XI:                        # |x|^2 <= r2 and |x - p|^2 <= 1, exactly
    assert sum(v * v for v in V) * r2.denominator <= r2.numerator * d * d, 'point outside the ball'
    for U, e in PI:
        assert sum((v * e - u * d) ** 2 for v, u in zip(V, U)) <= (d * e) ** 2, 'point outside a contact ball'
N = len(XI); E = []; tn, td = T2.numerator, T2.denominator
for a in range(N):
    Va, da = XI[a]
    for b in range(a + 1, N):
        Vb, db = XI[b]
        if sum((x * db - y * da) ** 2 for x, y in zip(Va, Vb)) * td >= tn * (da * db) ** 2: E.append((a, b))
print(json.dumps({'k': k, 'r2': float(r2), 'T': float(T2) ** 0.5, 'N': N, 'far_edges': len(E), 'exact_sec': round(time.time() - t0, 1)}), flush=True)
v = lambda i, c: 5 * i + c + 1; cnf = sys.argv[1].replace('.json', '') + '_check.cnf'; drat = cnf.replace('.cnf', '.drat')
with open(cnf, 'w') as f:
    f.write('p cnf %d %d\n' % (5 * N, N + 5 * len(E)))
    for i in range(N): f.write(' '.join(str(v(i, c)) for c in range(5)) + ' 0\n')
    for a, b in E:
        for c in range(5): f.write('-%d -%d 0\n' % (v(a, c), v(b, c)))
rk = subprocess.run([KIS, '-q', cnf, drat, '--no-binary'], capture_output=True, text=True).returncode
dt = subprocess.run([DT, cnf, drat], capture_output=True, text=True).stdout
verdict = [l for l in dt.splitlines() if l.startswith('s ')]
print(json.dumps({'kissat_rc': rk, 'drat_trim': verdict, 'sec': round(time.time() - t0, 1)}), flush=True)
assert rk == 20 and verdict == ['s VERIFIED']
print('CERTIFIED: beta_5(Omega) >= sqrt(%s) = %.9f' % (T2, float(T2) ** 0.5))
