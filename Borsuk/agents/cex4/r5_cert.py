#!/usr/bin/env python3
"""cex4 R5 certificate: exact lower bound beta_5(Omega_5(P'')) >= T for an explicit rational five-contact configuration P''
in R5 (3/8 < r'' <= 0.384), from a float UNSAT set S (r5_cegar.py output) of Omega_5(P) at threshold t.
Steps: rational sphere radius R; contacts rationalised on S(0, R) by inverse stereographic projection (exact |p|^2 = R^2);
shrink by (1 - eps) so that all contact distances are <= 1 exactly; exact barycentric weights > 0; sample points rounded
to rationals and shrunk toward 0 until exactly inside Omega_5(P''); far graph at the rational threshold T (exact);
UNSAT core by assumptions (CaDiCaL), then kissat + DRAT + drat-trim on the core.  Writes OUT.json (P'', r'', T, points).
Usage: r5_cert.py EDGES S.npy t OUT [KISSAT DRATTRIM]"""
import os as _paths_os
from shutil import which as _paths_which
import sys, json, subprocess, os, numpy as np
from fractions import Fraction as Fr
sys.path.insert(0, 'Borsuk/agents/cex4')
from r5lib import embed
from pysat.solvers import Cadical153
e = [float(x) for x in sys.argv[1].split(',')]; S = np.load(sys.argv[2]); t = float(sys.argv[3]); out = sys.argv[4]
KIS = sys.argv[5] if len(sys.argv) > 5 else (_paths_os.environ.get('KISSAT', _paths_which('kissat') or 'kissat'))
DT = sys.argv[6] if len(sys.argv) > 6 else (_paths_os.environ.get('DRAT_TRIM', _paths_which('drat-trim') or 'drat-trim'))
P, r = embed(e)
# the UNSAT set was computed for this P: its first 5 rows are P (r5_cegar starts with P) -> align by nearest
Rf = Fr(int(np.sqrt(r) * 10 ** 7), 10 ** 7)            # rational radius slightly below sqrt(r)
def stereo_rational(p, R):
    # inverse stereographic projection from N = (0, 0, 0, R): u = R p[:3] / (R - p[3]) -> point on S(0, R)
    Rf_ = float(R); u = Rf_ * p[:3] / (Rf_ - p[3]); uq = [Fr(round(x * 10 ** 9), 10 ** 9) for x in u]
    n2 = sum(x * x for x in uq); R2 = R * R
    return [2 * R2 * x / (n2 + R2) for x in uq] + [R * (n2 - R2) / (n2 + R2)]
Pr = [stereo_rational(p * float(Rf) / np.sqrt(r), Rf) for p in P]
d2 = lambda a, b: sum((x - y) ** 2 for x, y in zip(a, b))
mx = max(d2(Pr[i], Pr[j]) for i in range(5) for j in range(i + 1, 5))
# shrink factor so that the largest contact distance^2 is <= 1
eps = Fr(0)
if mx > 1:
    import math
    lam = Fr(1, 1) / Fr(math.ceil(float(mx) ** 0.5 * 10 ** 9 + 1), 10 ** 9)   # lam <= 1/sqrt(mx)
    while lam * lam * mx > 1: lam -= Fr(1, 10 ** 9)
else:
    lam = Fr(1)
Pr = [[lam * x for x in p] for p in Pr]; r2 = sum(x * x for x in Pr[0])
assert all(sum(x * x for x in p) == r2 for p in Pr)
assert all(d2(Pr[i], Pr[j]) <= 1 for i in range(5) for j in range(i + 1, 5))
assert Fr(3, 8) < r2 <= Fr(384, 1000), float(r2)
# exact barycentric weights: solve sum lam_i p_i = 0, sum lam_i = 1 (Gaussian elimination over Q)
A = [[Pr[i][k] for i in range(5)] + [Fr(0)] for k in range(4)] + [[Fr(1)] * 5 + [Fr(1)]]
for col in range(5):
    piv = next(rw for rw in range(col, 5) if A[rw][col] != 0); A[col], A[piv] = A[piv], A[col]
    for rw in range(5):
        if rw != col and A[rw][col] != 0:
            f = A[rw][col] / A[col][col]; A[rw] = [a - f * b for a, b in zip(A[rw], A[col])]
w = [A[i][5] / A[i][i] for i in range(5)]; assert all(x > 0 for x in w), w
def inside(s):
    return sum(x * x for x in s) <= r2 and all(d2(s, p) <= 1 for p in Pr)
pts = [list(p) for p in Pr]
for s in S[5:]:
    sq = [Fr(round(x * 10 ** 9), 10 ** 9) for x in s]; f = Fr(1)
    while not inside([f * x for x in sq]):
        f -= Fr(1, 10 ** 6)
        assert f > Fr(9, 10)
    pts.append([f * x for x in sq])
N = len(pts)
# exact squared distances; threshold T^2 = largest rational <= min over the float far pairs
Sf = np.array([[float(x) for x in p] for p in pts]); D2f = ((Sf[:, None] - Sf[None]) ** 2).sum(-1)
far = [(a, b) for a in range(N) for b in range(a + 1, N) if D2f[a, b] >= (t - 2e-6) ** 2]
T2 = min(d2(pts[a], pts[b]) for a, b in far)
T2 = Fr(int(T2 * 10 ** 8), 10 ** 8)       # round down
far = [(a, b) for a, b in far if d2(pts[a], pts[b]) >= T2]
# UNSAT core with selectors
K = 5; v = lambda i, c: i * K + c + 1; sel = lambda i: N * K + i + 1
s = Cadical153()
for i in range(N): s.add_clause([-sel(i)] + [v(i, c) for c in range(K)])
for a, b in far:
    for c in range(K): s.add_clause([-v(a, c), -v(b, c)])
assm = [sel(i) for i in range(N)]
for it in range(3):
    ok = s.solve(assumptions=assm)
    if ok: print('SAT at T', float(T2) ** 0.5); sys.exit(1)
    core = sorted(set(abs(l) - N * K - 1 for l in s.get_core())); assm = [sel(i) for i in core]
    print('core size', len(core))
s.delete()
keep = core; idx = {o: n for n, o in enumerate(keep)}
fk = [(idx[a], idx[b]) for a, b in far if a in idx and b in idx]
cnf = out + '.cnf'
with open(cnf, 'w') as f:
    f.write('p cnf %d %d\n' % (len(keep) * K, len(keep) + len(fk) * K))
    for i in range(len(keep)): f.write(' '.join(str(v(i, c)) for c in range(K)) + ' 0\n')
    for a, b in fk:
        for c in range(K): f.write('-%d -%d 0\n' % (v(a, c), v(b, c)))
rk = subprocess.run([KIS, '-q', cnf, out + '.drat', '--no-binary'], capture_output=True, text=True).returncode
dt = subprocess.run([DT, cnf, out + '.drat'], capture_output=True, text=True).stdout
verdict = [l for l in dt.splitlines() if l.startswith('s ')]
res = {'r2': str(r2), 'r2_float': float(r2), 'T2': str(T2), 'T': float(T2) ** 0.5, 'N_all': N, 'N_core': len(keep), 'far_edges_core': len(fk), 'kissat_rc': rk, 'drat_trim': verdict,
       'weights': [str(x) for x in w], 'contacts': [[str(x) for x in p] for p in Pr], 'points': [[str(x) for x in pts[i]] for i in keep]}
json.dump(res, open(out + '.json', 'w'))
print(json.dumps({k: v for k, v in res.items() if k not in ('contacts', 'points', 'weights')}))
