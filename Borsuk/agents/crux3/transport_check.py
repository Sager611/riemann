#!/usr/bin/env python3
"""transport_check.py (agent crux3): Θ1 by REDUCTION to crux's certificate.  (1) Regenerate crux's band CNF from
agents/crux/aws/band/w_s103/points.txt exactly as crux_cert.py --band does (T = 9799/10000; edge order, greedy 5-clique, header) and
compare its sha256 with crux's SHA256SUMS (207b2bef...); crux verified that CNF UNSAT (kissat + drat-trim 's VERIFIED', PAIR.md 06:13 UTC),
and we re-run kissat + drat-trim on it when --rerun is given.  (2) Exact transport: the points shrunk by 1 - 1/1000 and the exact
near-degenerate Open4 contacts of transport.py (asserted there: contacts on |q|^2 = 1/3, weights > 0, every point strictly inside and
within 1 of every contact, contacts pairwise <= 1); every crux edge (9799/10000)^2 <= d^2 <= 1 becomes an edge of the shrunk graph with
threshold T' = 9789/10000: (0.999)^2 d^2 in [T'^2, 1] (checked exactly for every edge).  Hence every 5-colouring of the shrunk set has a
monochromatic pair at distance in [T', 1]: no fixed rule at that Open4 configuration has margin > 1 - T' = 2.11 %.
Usage: transport_check.py [--rerun]"""
import os as _paths_os
from tempfile import gettempdir as _paths_tmp
from shutil import which as _paths_which
import sys, os, hashlib, subprocess, json, numpy as np
from fractions import Fraction as Fr
pts_file = 'Borsuk/agents/crux/aws/band/w_s103/points.txt'
lines = [l.split() for l in open(pts_file) if l.strip() and not l.startswith('#')]
DEN = int(lines[0][0].split('/')[1]); Z = [[int(t.split('/')[0]) for t in l] for l in lines]
assert hashlib.sha256(open(pts_file, 'rb').read()).hexdigest() == '2b5cfe721f21556576e9af0eba0d672c8f264978c9055a76b341913cc06e63cc'
Zi = np.array(Z, dtype=np.int64); n = len(Zi); TN, TD = 9799, 10000; D2 = DEN * DEN
E = []
lhs_scale = TD * TD; rhs = TN * TN * D2
for i in range(n):
    S = np.sum((Zi[i + 1:] - Zi[i]) ** 2, axis=1).astype(object)
    for k in np.flatnonzero(np.array([s * lhs_scale >= rhs and s <= D2 for s in S], bool)): E.append((i, i + 1 + int(k)))
adj = [set() for _ in range(n)]
for a, b in E: adj[a].add(b); adj[b].add(a)
Q = []
order = sorted(range(n), key=lambda v: -len(adj[v]))
for v0 in order[:300]:
    C = [v0]
    for v in sorted(adj[v0], key=lambda v: -len(adj[v])):
        if all(v in adj[q] for q in C): C.append(v)
        if len(C) == 5: break
    if len(C) > len(Q): Q = C
    if len(Q) == 5: break
k = 5; out = ['p cnf %d %d\n' % (n * k, n + k * len(E) + len(Q))]
for v in range(n): out.append(' '.join(str(v * k + c + 1) for c in range(k)) + ' 0\n')
for a, b in E:
    for c in range(k): out.append('-%d -%d 0\n' % (a * k + c + 1, b * k + c + 1))
for c, q in enumerate(Q): out.append('%d 0\n' % (q * k + c + 1))
cnf = ''.join(out).encode(); h = hashlib.sha256(cnf).hexdigest()
res = {'crux_cnf_sha256': h, 'matches_crux_SHA256SUMS': h == '207b2bef639715330feae777a404f4164763724816a7b32f6c44e32a14b825e0', 'edges': len(E), 'clique': Q}
# exact transport of every crux edge into [T', 1] after the shrink by 999/1000
s2 = Fr(999, 1000) ** 2; Tp2 = Fr(9789, 10000) ** 2; ok = True
for a, b in E:
    d2 = Fr(int(sum((Zi[a] - Zi[b]).astype(object) ** 2)), D2) * s2
    ok &= Tp2 <= d2 <= 1
res['every_crux_edge_in_shrunk_band'] = bool(ok)
if '--rerun' in sys.argv:
    open((_paths_os.path.join(_paths_tmp(), 'crux3_cruxcert.cnf')), 'wb').write(cnf)
    rk = subprocess.run([(_paths_os.environ.get('KISSAT', _paths_which('kissat') or 'kissat')), '-q', (_paths_os.path.join(_paths_tmp(), 'crux3_cruxcert.cnf')), (_paths_os.path.join(_paths_tmp(), 'crux3_cruxcert.drat')), '--no-binary'], capture_output=True, text=True).returncode
    dt = subprocess.run([(_paths_os.environ.get('DRAT_TRIM', _paths_which('drat-trim') or 'drat-trim')), (_paths_os.path.join(_paths_tmp(), 'crux3_cruxcert.cnf')), (_paths_os.path.join(_paths_tmp(), 'crux3_cruxcert.drat'))], capture_output=True, text=True).stdout if rk == 20 else ''
    res['rerun_kissat_rc'] = rk; res['rerun_drat_trim'] = 's VERIFIED' if 's VERIFIED' in dt else dt[-200:]
print(json.dumps(res), flush=True)
