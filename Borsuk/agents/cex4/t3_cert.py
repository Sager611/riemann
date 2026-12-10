#!/usr/bin/env python3
"""cex4 type-3 crux certificate: exact lower bound beta_5(Omega_3) >= sqrt(T2) for the crux outer body
    Omega_3 = B(0, sqrt(1/3)) cap_i B(p_i, 1),  p_i = Q_i - c,  Q = (0,0,0,0), (1,0,0,0), (1/2,1/2,1/2,1/2),  c = (1/2,1/6,1/6,1/6)
(an exact rational unit equilateral triangle with circumcentre 0 and r = 1/3), from a float UNSAT set S of the body EQ:1/3
(body_cegar.py: first three rows = contacts on the circle of radius sqrt(1/3) in the x1x2-plane at 0, 120, 240 degrees).
Steps: orthogonal map M (x1x2-plane -> plane of the p_i, contacts onto contacts); points rounded to rationals (1e-12) and
shrunk toward 0 until exactly inside Omega_3; far graph at T2 (exact; default T2 = t^2 as a fraction); UNSAT core
(CaDiCaL, selectors); kissat + DRAT + drat-trim; JSON for cert_check.py (r2 = 1/3, weights 1/3).
Usage: t3_cert.py S.npy T2 OUT [KISSAT DRATTRIM]     (T2 a fraction, e.g. 1)"""
import os as _paths_os
from shutil import which as _paths_which
import sys, json, subprocess, numpy as np
from fractions import Fraction as Fr
from pysat.solvers import Cadical153
S = np.load(sys.argv[1]); T2 = Fr(sys.argv[2]); out = sys.argv[3]
KIS = sys.argv[4] if len(sys.argv) > 4 else (_paths_os.environ.get('KISSAT', _paths_which('kissat') or 'kissat'))
DT = sys.argv[5] if len(sys.argv) > 5 else (_paths_os.environ.get('DRAT_TRIM', _paths_which('drat-trim') or 'drat-trim'))
Q = [[Fr(0)] * 4, [Fr(1), Fr(0), Fr(0), Fr(0)], [Fr(1, 2)] * 4]; c = [sum(q[k] for q in Q) / 3 for k in range(4)]
Pq = [[q[k] - c[k] for k in range(4)] for q in Q]; r2 = Fr(1, 3)
d2 = lambda a, b: sum((x - y) ** 2 for x, y in zip(a, b))
assert all(sum(x * x for x in p) == r2 for p in Pq) and all(d2(Pq[i], Pq[j]) == 1 for i in range(3) for j in range(i))
Pf = np.array([[float(x) for x in p] for p in Pq]); R = np.sqrt(1 / 3)
f1 = Pf[0] / R; f2 = (Pf[1] - (Pf[1] @ f1) * f1); f2 /= np.linalg.norm(f2)   # p_2 at +120 degrees from p_1
if Pf[2] @ f2 > 0: raise SystemExit('orientation')
Bc = np.linalg.svd(np.vstack([f1, f2]))[2][2:]; M = np.vstack([f1, f2, Bc]).T  # columns: images of e1..e4
assert np.allclose(M.T @ M, np.eye(4))
E = S[:3]; assert np.allclose(E @ M.T, Pf, atol=1e-12), 'contact alignment'
def inside(x): return sum(v * v for v in x) <= r2 and all(d2(x, p) <= 1 for p in Pq)
pts = [list(p) for p in Pq]
for s in S[3:] @ M.T:
    sq = [Fr(round(v * 10 ** 12), 10 ** 12) for v in s]; f = Fr(1)
    while not inside([f * v for v in sq]):
        f -= Fr(1, 10 ** 12) if f > 1 - Fr(1, 10 ** 9) else Fr(1, 10 ** 9)
        assert f > Fr(99, 100)
    pts.append([f * v for v in sq])
N = len(pts); Xf = np.array([[float(v) for v in p] for p in pts]); D2f = ((Xf[:, None] - Xf[None]) ** 2).sum(-1)
cand = [(a, b) for a in range(N) for b in range(a + 1, N) if D2f[a, b] >= float(T2) - 1e-9]
far = [(a, b) for a, b in cand if d2(pts[a], pts[b]) >= T2]
print(json.dumps({'N': N, 'float_candidates': len(cand), 'exact_far': len(far)}), flush=True)
K = 5; v = lambda i, k: i * K + k + 1; sel = lambda i: N * K + i + 1
s = Cadical153()
for i in range(N): s.add_clause([-sel(i)] + [v(i, k) for k in range(K)])
for a, b in far:
    for k in range(K): s.add_clause([-v(a, k), -v(b, k)])
assm = [sel(i) for i in range(N)]
for it in range(3):
    if s.solve(assumptions=assm): print('SAT at T2', T2); sys.exit(1)
    core = sorted(set(abs(l) - N * K - 1 for l in s.get_core())); assm = [sel(i) for i in core]; print('core size', len(core), flush=True)
s.delete(); idx = {o: n for n, o in enumerate(core)}; fk = [(idx[a], idx[b]) for a, b in far if a in idx and b in idx]
cnf = out + '.cnf'
with open(cnf, 'w') as f:
    f.write('p cnf %d %d\n' % (len(core) * K, len(core) + len(fk) * K))
    for i in range(len(core)): f.write(' '.join(str(v(i, k)) for k in range(K)) + ' 0\n')
    for a, b in fk:
        for k in range(K): f.write('-%d -%d 0\n' % (v(a, k), v(b, k)))
rk = subprocess.run([KIS, '-q', cnf, out + '.drat', '--no-binary'], capture_output=True, text=True).returncode
dt = subprocess.run([DT, cnf, out + '.drat'], capture_output=True, text=True).stdout
verdict = [l for l in dt.splitlines() if l.startswith('s ')]
res = {'r2': str(r2), 'r2_float': float(r2), 'T2': str(T2), 'T': float(T2) ** 0.5, 'N_all': N, 'N_core': len(core), 'far_edges_core': len(fk),
       'kissat_rc': rk, 'drat_trim': verdict, 'weights': ['1/3'] * 3, 'contacts': [[str(x) for x in p] for p in Pq],
       'points': [[str(x) for x in pts[i]] for i in core]}
json.dump(res, open(out + '.json', 'w'))
print(json.dumps({k: v for k, v in res.items() if k not in ('contacts', 'points', 'weights')}))
