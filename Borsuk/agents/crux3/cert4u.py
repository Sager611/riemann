#!/usr/bin/env python3
"""cert4u.py (agent crux3): EXACT certificate that the uniform-margin finite obligation Open4Fin(r4, eta) (lean/FiniteMargin.lean)
FAILS for eta > 1 - T: an explicit finite set F in the Open4 regime (R^2 = 1/3: smallest ball B(0, R), four affinely independent
contacts with positive weights, only the contacts on the sphere, so no 3-contact representation; diam F <= 1) whose far graph
(pairs at distance >= T) is not 5-colourable, i.e. every 5-colouring of F has a monochromatic pair at distance >= T > 1 - eta.
Configurations: crux4 (contacts (1/3)(+-1,+-1,+-1), x4 = 0) or neardeg (transport.py's exact rational contacts, delta = 1e-4 deg,
eps = 1e-2 deg).  Input: float points (npy) found by dcegar.py; points within 1e-9 of a contact are replaced by the exact contact, the
others are shrunk by 1 - 1e-7 toward 0 and rounded to 1/(3*10^16).  Exact checks in Fractions; CNF with 5-clique symmetry breaking;
kissat + drat-trim.  Usage: cert4u.py POINTS.npy crux4|neardeg Tnum Tden OUTPREFIX"""
import os as _paths_os
from shutil import which as _paths_which
import sys, json, math, subprocess, time, itertools, numpy as np
from fractions import Fraction as Fr
t0 = time.time(); Y = np.load(sys.argv[1])[:, :4]; CONF = sys.argv[2]; Tn, Td = int(sys.argv[3]), int(sys.argv[4]); OUT = sys.argv[5]
KIS = (_paths_os.environ.get('KISSAT', _paths_which('kissat') or 'kissat')); DT = (_paths_os.environ.get('DRAT_TRIM', _paths_which('drat-trim') or 'drat-trim'))
R2 = Fr(1, 3)
def rat_sphere_general(target, R2, base, D=10 ** 12):
    """exact rational point of the 2-sphere |u|^2 = R2 (u in R^3) near target, by stereographic projection from the rational point base"""
    N = [Fr(c) for c in base]; assert sum(c * c for c in N) == R2
    d = [Fr(round((target[k] - float(N[k])) * D), D) for k in range(3)]
    dd = sum(c * c for c in d); s_ = -2 * sum(N[k] * d[k] for k in range(3)) / dd
    u = [N[k] + s_ * d[k] for k in range(3)]; assert sum(c * c for c in u) == R2
    return u
if CONF.startswith('body:'):
    # body:<json with float contacts P in the hyperplane x4 = 0>:<p>/<q> exact R^2
    _, bj, r2s = CONF.split(':'); R2 = Fr(r2s); B = json.load(open(bj)); Pf = np.array(B['P'], float)
    assert np.all(np.abs(Pf[:, 3]) < 1e-12), 'contacts must lie in x4 = 0'
    base = None
    for m in range(1, 200):
        lim = int(math.isqrt(int(R2 * m * m))) + 1
        for a in range(lim + 1):
            for b in range(a + 1):
                rest = R2 * m * m - a * a - b * b
                if rest < 0: break
                if rest.denominator == 1 and math.isqrt(int(rest)) ** 2 == int(rest):
                    base = (Fr(a, m), Fr(b, m), Fr(math.isqrt(int(rest)), m)); break
            if base: break
        if base: break
    assert base, 'no rational point found'
    Q = [[*rat_sphere_general(p[:3], R2, base), Fr(0)] for p in Pf]
    assert all(sum((a - b) ** 2 for a, b in zip(Q[i], Q[j])) < 1 for i in range(4) for j in range(i + 1, 4)), 'contact edge >= 1: use a body with edges < 1'
elif CONF == 'crux4':
    Q = [[Fr(a, 3), Fr(b, 3), Fr(c, 3), Fr(0)] for a, b, c in [(1, 1, 1), (1, -1, -1), (-1, 1, -1), (-1, -1, 1)]]
else:
    def rat_sphere(target, D=10 ** 12):
        N = (Fr(1), Fr(1), Fr(1)); d = [Fr(round((target[k] - 1) * D), D) for k in range(3)]
        dd = sum(c * c for c in d); s = -2 * sum(N[k] * d[k] for k in range(3)) / dd
        u = [N[k] + s * d[k] for k in range(3)]; assert sum(c * c for c in u) == 3
        return [u[0] / 3, u[1] / 3, Fr(0), u[2] / 3]
    R = 1 / math.sqrt(3); dl, ep = math.radians(1e-4), math.radians(1e-2)
    tg = [[3 * R * math.cos(dl) * math.cos(math.radians(a)), 3 * R * math.cos(dl) * math.sin(math.radians(a)), -3 * R * math.sin(dl)] for a in (0, 120, 240)]
    tg.append([3 * R * math.cos(ep), 0.0, 3 * R * math.sin(ep)]); Q = [rat_sphere(t) for t in tg]
assert all(sum(c * c for c in q) == R2 for q in Q)
# exact weights in the affine hull (coordinates where the contacts vary) -> unique positive solution
cols = [k for k in range(4) if len(set(q[k] for q in Q)) > 1]
M = [[Q[i][k] for i in range(4)] for k in cols] + [[Fr(1)] * 4]; rhs = [Fr(0)] * len(cols) + [Fr(1)]
assert len(M) == 4, 'contacts must span a 3-dim affine subspace through 0 (one constant zero coordinate)'
assert all(all(q[k] == 0 for q in Q) for k in range(4) if k not in cols)
Aug = [row[:] + [rhs[r]] for r, row in enumerate(M)]
for c in range(4):
    p = next(r for r in range(c, 4) if Aug[r][c] != 0); Aug[c], Aug[p] = Aug[p], Aug[c]
    for r in range(4):
        if r != c and Aug[r][c] != 0:
            f = Aug[r][c] / Aug[c][c]; Aug[r] = [Aug[r][k] - f * Aug[c][k] for k in range(5)]
lam = [Aug[i][4] / Aug[i][i] for i in range(4)]; assert all(l > 0 for l in lam), lam
Qf = np.array([[float(c) for c in q] for q in Q]); Dn = 3 * 10 ** 16; pts = [list(q) for q in Q]
for y in Y:
    if np.min(np.linalg.norm(Qf - y, axis=1)) < 1e-9: continue
    pts.append([Fr(int(round(float(v) * (1 - 1e-7) * Dn)), Dn) for v in y])
n = len(pts); d2 = lambda x, y: sum((a - b) ** 2 for a, b in zip(x, y))
assert all(sum(c * c for c in x) < R2 for x in pts[4:]), 'a non-contact point is not strictly inside the ball'
assert len(set(tuple(x) for x in pts)) == n
D = [[d2(pts[i], pts[j]) if j > i else None for j in range(n)] for i in range(n)]
assert all(D[i][j] <= 1 for i in range(n) for j in range(i + 1, n)), 'diameter > 1'
import os
NOC = os.environ.get('NOCONTACT', '0') == '1'; SL = Fr(os.environ.get('SLACK', '0'))
if SL > 0:   # family mode: every non-contact point within 1 - SL of every contact (exact)
    assert all(D[i][j] <= (1 - SL) ** 2 for i in range(4) for j in range(4, n)), 'slack violated'
T2 = Fr(Tn * Tn, Td * Td); TS2 = (Fr(Tn, Td) + SL) ** 2
# family mode (SL > 0): contact-contact pairs are not edges; contact-point pairs are edges only if >= T + SL (robust)
E = [(i, j) for i in range(n) for j in range(i + 1, n)
     if not (NOC and i < 4) and not (SL > 0 and j < 4) and D[i][j] >= (TS2 if (SL > 0 and i < 4) else T2)]
adj = [set() for _ in range(n)]
for a, b in E: adj[a].add(b); adj[b].add(a)
clique = None
for c in itertools.combinations(sorted(range(n), key=lambda i: -len(adj[i]))[:40], 5):
    if all(b in adj[a] for a, b in itertools.combinations(c, 2)): clique = c; break
if clique is None:      # greedy largest clique (size <= 5) from high-degree starts; a k-clique with colours 0..k-1 is valid symmetry
    best = []           # breaking (any proper colouring can be permuted to it); k = 4 already breaks all 120 permutations
    for s0 in sorted(range(n), key=lambda i: -len(adj[i]))[:300]:
        C = [s0]
        for w in sorted(adj[s0], key=lambda i: -len(adj[i])):
            if all(w in adj[x] for x in C): C.append(w)
            if len(C) == 5: break
        if len(C) > len(best): best = C
        if len(best) >= 4: break
    clique = tuple(best) if len(best) >= 2 else None
v = lambda a, c: 5 * a + c + 1
cl = [[v(a, c) for c in range(5)] for a in range(n)] + [[-v(a, c), -v(b, c)] for a, b in E for c in range(5)]
if clique: cl += [[v(a, k)] for k, a in enumerate(clique)]
with open(OUT + '.cnf', 'w') as f:
    f.write('p cnf %d %d\n' % (5 * n, len(cl)))
    for c in cl: f.write(' '.join(map(str, c)) + ' 0\n')
rk = subprocess.run([KIS, '-q', OUT + '.cnf', OUT + '.drat', '--no-binary'], capture_output=True, text=True).returncode
dt = subprocess.run([DT, OUT + '.cnf', OUT + '.drat'], capture_output=True, text=True).stdout if rk == 20 else ''
res = {'R2': str(R2), 'slack': str(SL), 'nocontact_graph': NOC, 'claim': 'finite Open4-regime set (R^2 = ' + str(R2) + ', contacts below with positive weights, only contacts on the sphere, diam <= 1) whose far graph at T is not 5-colourable => Open4Fin(r4, eta) fails for every r4 > ' + str(R2) + ' and eta > 1 - T',
       'conf': CONF, 'contacts': [[str(c) for c in q] for q in Q], 'weights': [float(l) for l in lam], 'T': '%d/%d' % (Tn, Td),
       'n_points': n, 'far_edges': len(E), 'clique': clique, 'kissat_rc': rk, 'drat_trim': 's VERIFIED' if 's VERIFIED' in dt else dt[-200:],
       'sec': round(time.time() - t0, 1), 'points': [[str(c) for c in x] for x in pts]}
json.dump(res, open(OUT + '.json', 'w')); print(json.dumps({k: res[k] for k in res if k not in ('points', 'contacts')}), flush=True)
