#!/usr/bin/env python3
"""Check: the orthogonality graph of the 63 vectors in h4_01_core63.txt is not 5-colourable.
Exact arithmetic in Z[phi] (phi^2 = phi + 1); writes the CNF, runs kissat with DRAT output and drat-trim.
Usage: python3 Borsuk/certs/d1_orth/check_core63.py   (needs kissat and drat-trim paths below)"""
import os as _paths_os
from tempfile import gettempdir as _paths_tmp
from shutil import which as _paths_which
import subprocess, sys, os
KIS = (_paths_os.environ.get('KISSAT', _paths_which('kissat') or 'kissat')); DT = (_paths_os.environ.get('DRAT_TRIM', _paths_which('drat-trim') or 'drat-trim'))
V = []
for line in open('Borsuk/certs/d1_orth/h4_01_core63.txt'):
    if line.startswith('#'): continue
    t = list(map(int, line.split())); V.append([(t[2 * i], t[2 * i + 1]) for i in range(4)])
def mul(x, y):  # (a + b phi)(c + d phi) = ac + (ad + bc) phi + bd phi^2, phi^2 = phi + 1
    a, b = x; c, d = y; return (a * c + b * d, a * d + b * c + b * d)
def ip(u, v):
    s = (0, 0)
    for x, y in zip(u, v): m = mul(x, y); s = (s[0] + m[0], s[1] + m[1])
    return s
n = len(V); E = [(i, j) for i in range(n) for j in range(i + 1, n) if ip(V[i], V[j]) == (0, 0)]
assert all(ip(v, v) == ip(V[0], V[0]) for v in V), 'not on one sphere'
k = 5; cls = [[k * i + c + 1 for c in range(k)] for i in range(n)]
for (i, j) in E:
    for c in range(k): cls.append([-(k * i + c + 1), -(k * j + c + 1)])
cls.append([k * E[0][0] + 1]); cls.append([k * E[0][1] + 2])
fn = (_paths_os.path.join(_paths_tmp(), 'core63.cnf'))
with open(fn, 'w') as f:
    f.write('p cnf %d %d\n' % (k * n, len(cls)))
    for c in cls: f.write(' '.join(map(str, c)) + ' 0\n')
r = subprocess.run([KIS, '-q', fn, (_paths_os.path.join(_paths_tmp(), 'core63.drat')), '--no-binary'], capture_output=True, text=True)
print('vectors', n, 'orthogonal pairs', len(E), 'kissat rc', r.returncode, '(20 = UNSAT)')
d = subprocess.run([DT, fn, (_paths_os.path.join(_paths_tmp(), 'core63.drat'))], capture_output=True, text=True)
print([l for l in d.stdout.splitlines() if l.startswith('s ')])
