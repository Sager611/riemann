#!/usr/bin/env python3
"""transport.py (agent crux3): move crux's certified type-3 band obstruction (agents/crux/aws/band/w_s103/points.txt: 2,203 rational
points of the type-3 crux body, band [0.9799, 1] not 5-colourable) into an exact NEAR-DEGENERATE Open4 configuration:
contacts q_1..q_3 = crux triangle tilted to latitude -delta, q_4 = next to p_1 at latitude +eps (all in the hyperplane x3 = 0, exact
rational points of the sphere |q|^2 = 1/3), 0 strictly inside conv{q_i} (weights solved exactly, all > 0); the obstruction points
are shrunk by 1 - kappa (kappa = 1/10000) toward 0.  Exact checks: |q_i|^2 = 1/3, affine independence, weights > 0, contacts pairwise
<= 1, every point strictly inside B(0, R) and within 1 of every contact.  Then every pair {x, y} of the set at distance <= 1, together
with the four contacts, is a finite set in the Open4 regime (diam <= 1, smallest ball B(0, R), r = 1/3, 4-contact representation, no
3-contact representation since only the q_i lie on the sphere and 0 is interior to their tetrahedron).  The band graph [T', 1]
(T' = 9798/10000 <= 0.9799 (1 - kappa)) is written as CNF and refuted by kissat + drat-trim  =>  at this Open4 configuration no fixed
rule has margin >= 1 - T'  =>  the uniform fixed-rule margin over Open4 is < 2.02 %.
Usage: transport.py POINTS.txt OUTPREFIX [delta_deg eps_deg]"""
import os as _paths_os
from shutil import which as _paths_which
import sys, json, subprocess, time, math
from fractions import Fraction as Fr
t0 = time.time(); OUT = sys.argv[2]
DEL = float(sys.argv[3]) if len(sys.argv) > 3 else 1e-4; EPS = float(sys.argv[4]) if len(sys.argv) > 4 else 1e-2
KD = int(sys.argv[5]) if len(sys.argv) > 5 else 1000                     # kappa = 1/KD
KIS = (_paths_os.environ.get('KISSAT', _paths_which('kissat') or 'kissat')); DT = (_paths_os.environ.get('DRAT_TRIM', _paths_which('drat-trim') or 'drat-trim'))
lines = [l.split() for l in open(sys.argv[1]) if l.strip() and not l.startswith('#')]
DEN = int(lines[0][0].split('/')[1]); assert all(int(t.split('/')[1]) == DEN for l in lines for t in l)
A = [[int(t.split('/')[0]) for t in l] for l in lines]; n = len(A)
# rational point of the 2-sphere u1^2 + u2^2 + u4^2 = 3 near a target (stereographic from N = (1, 1, 1)), q = u/3 with q3 = 0
def rat_sphere(target, D=10 ** 12):
    N = (Fr(1), Fr(1), Fr(1)); d = [Fr(round((target[k] - 1) * D), D) for k in range(3)]
    dd = sum(c * c for c in d); s = -2 * sum(N[k] * d[k] for k in range(3)) / dd
    u = [N[k] + s * d[k] for k in range(3)]; assert sum(c * c for c in u) == 3
    return [u[0] / 3, u[1] / 3, Fr(0), u[2] / 3]
R = 1 / math.sqrt(3); dl, ep = math.radians(DEL), math.radians(EPS)
ang = [0, 120, 240]
tg = [[3 * R * math.cos(dl) * math.cos(math.radians(a)), 3 * R * math.cos(dl) * math.sin(math.radians(a)), -3 * R * math.sin(dl)] for a in ang]
tg.append([3 * R * math.cos(ep), 0.0, 3 * R * math.sin(ep)])
Q = [rat_sphere(t) for t in tg]
assert all(sum(c * c for c in q) == Fr(1, 3) for q in Q)
# exact weights: sum lam_i q_i = 0 (coordinates 1, 2, 4), sum lam_i = 1
M = [[Q[i][k] for i in range(4)] for k in (0, 1, 3)] + [[Fr(1)] * 4]; b = [Fr(0), Fr(0), Fr(0), Fr(1)]
Aug = [row[:] + [b[r]] for r, row in enumerate(M)]
for c in range(4):
    p = next(r for r in range(c, 4) if Aug[r][c] != 0); Aug[c], Aug[p] = Aug[p], Aug[c]
    for r in range(4):
        if r != c and Aug[r][c] != 0:
            f = Aug[r][c] / Aug[c][c]; Aug[r] = [Aug[r][k] - f * Aug[c][k] for k in range(5)]
lam = [Aug[i][4] / Aug[i][i] for i in range(4)]     # unique solution => the 4x4 system is nonsingular => affinely independent
assert all(l > 0 for l in lam), lam
d2 = lambda x, y: sum((s - t) ** 2 for s, t in zip(x, y))
assert all(d2(Q[i], Q[j]) <= 1 for i in range(4) for j in range(i + 1, 4))
kap = Fr(1, KD); sh = 1 - kap
X = [[sh * Fr(a, DEN) for a in row] for row in A]
assert all(sum(c * c for c in x) < Fr(1, 3) for x in X), 'point not strictly inside the ball'
far_q = [i for i, x in enumerate(X) if any(d2(x, q) > 1 for q in Q)]
assert not far_q, ('points farther than 1 from a contact', len(far_q))
# band edges exactly: (T')^2 <= |x - y|^2 <= 1, integer arithmetic on the common denominator
Dc = KD * DEN; Z = [[a * (KD - 1) for a in row] for row in A]; DD = Dc * Dc
Td = 10000; Tn = int(math.floor(0.9799 * (1 - 1 / KD) * Td))           # T' <= 0.9799 (1 - kappa): all certified edges stay edges
E = []
for i in range(n):
    zi = Z[i]
    for j in range(i + 1, n):
        zj = Z[j]; s = (zi[0] - zj[0]) ** 2 + (zi[1] - zj[1]) ** 2 + (zi[2] - zj[2]) ** 2 + (zi[3] - zj[3]) ** 2
        if s <= DD and s * Td * Td >= Tn * Tn * DD: E.append((i, j))
v = lambda a, c: 5 * a + c + 1
cl = [[v(a, c) for c in range(5)] for a in range(n)] + [[-v(a, c), -v(b2, c)] for a, b2 in E for c in range(5)]
import itertools
adj = [set() for _ in range(n)]
for a, b2 in E: adj[a].add(b2); adj[b2].add(a)
clique = None                                     # symmetry breaking: colours of one 5-clique fixed (valid by colour permutation)
for a in sorted(range(n), key=lambda i: -len(adj[i]))[:200]:
    nb = sorted(adj[a], key=lambda i: -len(adj[i]))[:60]
    for c4 in itertools.combinations(nb, 4):
        if all(y in adj[x] for x, y in itertools.combinations(c4, 2)): clique = (a,) + c4; break
    if clique: break
if clique: cl += [[v(a, k)] for k, a in enumerate(clique)]
with open(OUT + '.cnf', 'w') as f:
    f.write('p cnf %d %d\n' % (5 * n, len(cl)))
    for c in cl: f.write(' '.join(map(str, c)) + ' 0\n')
rk = subprocess.run([KIS, '-q', OUT + '.cnf', OUT + '.drat', '--no-binary'], capture_output=True, text=True).returncode
dt = subprocess.run([DT, OUT + '.cnf', OUT + '.drat'], capture_output=True, text=True).stdout if rk == 20 else ''
res = {'claim': 'Open4 configuration (exact contacts below, r = 1/3, weights all > 0): every map of the shrunk crux points to {1..5} has a monochromatic pair at distance in [T_prime, 1]',
       'contacts': [[str(c) for c in q] for q in Q], 'weights': [str(l) for l in lam], 'weights_float': [float(l) for l in lam],
       'delta_deg': DEL, 'eps_deg': EPS, 'kappa': '1/%d' % KD, 'T_prime': '%d/%d' % (Tn, Td), 'n_points': n, 'band_edges': len(E), 'clique': clique, 'kissat_rc': rk,
       'drat_trim': 's VERIFIED' if 's VERIFIED' in dt else dt[-200:], 'sec': round(time.time() - t0, 1)}
json.dump(res, open(OUT + '.json', 'w')); print(json.dumps(res), flush=True)
