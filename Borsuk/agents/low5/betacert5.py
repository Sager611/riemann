"""betacert5.py — exact certificate that an exact admissible five-contact set (exactify5.py format) has NO 5-colouring with all
monochromatic distances < t (agent low5): far graph {|x - y|^2 >= t^2} built in exact integer arithmetic (contacts exact rationals),
CNF (5 colours, at-least-one + conflict clauses + one symmetry-breaking unit pair), kissat with a DRAT proof, drat-trim check.
UNSAT + "s VERIFIED" => beta5(K) >= t for this K (every partition of K into 5 parts has a part of diameter >= t).
Usage: betacert5.py SET.json t_num/t_den OUTPREFIX"""
import os as _paths_os
import sys, json, subprocess, numpy as np
from fractions import Fraction as Fr
D = json.load(open(sys.argv[1])); t = Fr(sys.argv[2]); OUT = sys.argv[3]; t2 = t * t
S = int(D['SCALE']); P = [[Fr(x) for x in p] for p in D['contacts']]; Y = np.array(D['points'], dtype=np.int64)
n = 5 + len(Y); E = []
# contact-contact and contact-point: exact fractions
pts = [None] * 5
for a in range(5):
    for b in range(a + 1, 5):
        if sum((P[a][i] - P[b][i]) ** 2 for i in range(4)) >= t2: E.append((a, b))
    for j, y in enumerate(Y):
        if sum((Fr(int(y[i]), S) - P[a][i]) ** 2 for i in range(4)) >= t2: E.append((a, 5 + j))
# point-point: integers, |dy|^2 >= t2 * S^2  <=>  |dy|^2 * t.den^2 >= t.num^2 * S^2  (Python ints for safety)
thr = t.numerator ** 2 * S * S; den2 = t.denominator ** 2
for i in range(len(Y)):
    d = ((Y[i + 1:] - Y[i]) ** 2).sum(1)
    for k in np.nonzero(d.astype(object) * den2 >= thr)[0]: E.append((5 + i, 5 + i + 1 + int(k)))
v = lambda i, c: 5 * i + c + 1
cls = [[v(i, c) for c in range(5)] for i in range(n)]
for (i, j) in E:
    for c in range(5): cls.append([-v(i, c), -v(j, c)])
if E: cls.append([v(E[0][0], 0)]); cls.append([v(E[0][1], 1)])
with open(OUT + '.cnf', 'w') as f:
    f.write(f'p cnf {5 * n} {len(cls)}\n'); f.writelines(' '.join(map(str, c)) + ' 0\n' for c in cls)
TOOLS = (_paths_os.environ.get('RIEMANN_PATH_FD007EDC89', 'input-fd007edc89') + '/')
k = subprocess.run([TOOLS + 'kissat/build/kissat', '-q', OUT + '.cnf', OUT + '.drat', '--no-binary'], capture_output=True, text=True)
res = 'UNSAT' if k.returncode == 20 else ('SAT' if k.returncode == 10 else f'kissat rc {k.returncode}')
ver = ''
if res == 'UNSAT':
    dt = subprocess.run([TOOLS + 'drat-trim/drat-trim', OUT + '.cnf', OUT + '.drat'], capture_output=True, text=True)
    ver = 'VERIFIED' if 's VERIFIED' in dt.stdout else 'NOT VERIFIED'
print(json.dumps({'set': sys.argv[1], 't': str(t), 'vertices': n, 'edges': len(E), 'kissat': res, 'drat_trim': ver}))
