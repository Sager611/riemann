#!/usr/bin/env python3
"""cert4.py (agent crux3): EXACT certificate for the regular four-contact outer body at r = 1/3 (crux4):
Omega = B(0, 1/sqrt3) cap_i B(q_i, 1) cap {x4 <= 1/2}, q_i = (1/3) s_i, s_i in {(1,1,1),(1,-1,-1),(-1,1,-1),(-1,-1,1)}, x4(q_i) = 0.
Input: float points (npy).  They are shrunk by 1 - 1e-7 and rounded to integers X / Dn (Dn = 3*10^16); membership is checked in
integer arithmetic.  Edges (exact): mode far: |x_a - x_b| >= T;  mode band: T <= |x_a - x_b| <= 1.  CNF: every point gets one of 5
colours, no monochromatic edge; symmetry breaking: the vertices of one 5-clique of the edge graph get colours 0..4 (valid: colours
can be permuted).  kissat (DRAT) + drat-trim.
Meaning of UNSAT: far: every closed 5-cover of Omega has a part of diameter >= T (relaxed covers);
band: every map Omega -> {1..5} has a monochromatic pair at distance in [T, 1], i.e. no FIXED rule splits all admissible crux4
sets (finite, diam <= 1, contacts included) with margin > 1 - T.
Usage: cert4.py POINTS.npy Tnum Tden far|band OUTPREFIX [KISSAT DRATTRIM]"""
import os as _paths_os
from shutil import which as _paths_which
import json, subprocess, sys, time, numpy as np
pts_f = np.load(sys.argv[1])[:, :4]; Tn, Td = int(sys.argv[2]), int(sys.argv[3]); MODE = sys.argv[4]; OUT = sys.argv[5]
KIS = sys.argv[6] if len(sys.argv) > 6 else (_paths_os.environ.get('KISSAT', _paths_which('kissat') or 'kissat'))
DT = sys.argv[7] if len(sys.argv) > 7 else (_paths_os.environ.get('DRAT_TRIM', _paths_which('drat-trim') or 'drat-trim'))
assert MODE in ('far', 'band'); t0 = time.time()
Dn = 3 * 10 ** 16; S = [(1, 1, 1), (1, -1, -1), (-1, 1, -1), (-1, -1, 1)]
Q = [tuple(s[k] * Dn // 3 for k in range(3)) + (0,) for s in S]
pts = sorted(set(tuple(int(round(float(v) * (1 - 1e-7) * Dn)) for v in x) for x in pts_f))
def inside(X):
    if 3 * sum(v * v for v in X) > Dn * Dn: return False
    if any(sum((a - b) ** 2 for a, b in zip(X, q)) > Dn * Dn for q in Q): return False
    return 2 * X[3] <= Dn
assert all(inside(X) for X in pts), 'point outside Omega'
n = len(pts); A = np.array(pts, dtype=object)
T2n, T2d = Tn * Tn, Td * Td; DD = Dn * Dn
# float prefilter, exact decision
F = np.array(pts, float) / Dn; nn = (F * F).sum(1); D2f = nn[:, None] + nn[None] - 2 * F @ F.T
lo = (Tn / Td) ** 2 - 1e-9; hi = 1 + 1e-9
E = []
for a in range(n):
    cand = np.flatnonzero((D2f[a, a + 1:] >= lo) & ((D2f[a, a + 1:] <= hi) if MODE == 'band' else True)) + a + 1
    for b in cand.tolist():
        d2 = sum((u - v) ** 2 for u, v in zip(pts[a], pts[b]))
        if d2 * T2d >= T2n * DD and (MODE == 'far' or d2 <= DD): E.append((a, b))
adj = [set() for _ in range(n)]
for a, b in E: adj[a].add(b); adj[b].add(a)
clique = []
for a in sorted(range(n), key=lambda i: -len(adj[i])):          # greedy 5-clique search
    def ext(cl, cand):
        if len(cl) == 5: return cl
        for b in sorted(cand, key=lambda i: -len(adj[i]))[:40]:
            res = ext(cl + [b], cand & adj[b])
            if res: return res
        return None
    res = ext([a], adj[a])
    if res: clique = res; break
v = lambda a, c: 5 * a + c + 1
clauses = [[v(a, c) for c in range(5)] for a in range(n)] + [[-v(a, c), -v(b, c)] for a, b in E for c in range(5)]
clauses += [[v(a, k)] for k, a in enumerate(clique)]
cnf = OUT + '.cnf'; drat = OUT + '.drat'
with open(cnf, 'w') as f:
    f.write('p cnf %d %d\n' % (5 * n, len(clauses)))
    for cl in clauses: f.write(' '.join(map(str, cl)) + ' 0\n')
rk = subprocess.run([KIS, '-q', cnf, drat, '--no-binary'], capture_output=True, text=True).returncode
dt = subprocess.run([DT, cnf, drat], capture_output=True, text=True).stdout if rk == 20 else ''
verdict = 's VERIFIED' if 's VERIFIED' in dt else ('s NOT VERIFIED' if 'NOT VERIFIED' in dt else ('SAT' if rk == 10 else dt[-300:]))
claim = ('every closed 5-cover of Omega_4(regular, r = 1/3, x4 <= 1/2) has a part of diameter >= T' if MODE == 'far' else
         'every map Omega_4(regular, r = 1/3, x4 <= 1/2) -> {1..5} has a monochromatic pair at distance in [T, 1]')
res = {'claim': claim, 'mode': MODE, 'T': '%d/%d' % (Tn, Td), 'Dn': Dn, 'n_points': n, 'edges': len(E), 'clique': clique,
       'clauses': len(clauses), 'kissat_rc': rk, 'drat_trim': verdict, 'sec': round(time.time() - t0, 1), 'points': [list(X) for X in pts]}
json.dump(res, open(OUT + '.json', 'w'))
print(json.dumps({k: res[k] for k in res if k != 'points'}), flush=True)
