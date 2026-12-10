#!/usr/bin/env python3
"""crux_cert.py - exact barrier certificate for the type-3 crux body (agent crux).

Body: Omega = B(0, 1/sqrt3) cap_i B(P_i, 1) cap {|x3| <= 1/2, x4 <= 1/2},  P_i = (cos t_i, sin t_i, 0, 0)/sqrt3,
t_i = 0, 120, 240 degrees (unit equilateral contact triangle on a great circle of the circumsphere, r = 1/3).
Input: points 'a/DEN b/DEN c/DEN d/DEN' with one common denominator DEN (crux_rationalize.py).  Checks, all exact (integers):
  |y|^2 < 1/3, |y3| <= 1/2, y4 <= 1/2, |y - P_i|^2 <= 1 (sign of A + B*sqrt3 with integers A, B), squared distances >= T^2;
writes the far-graph 5-colouring CNF (clique symmetry breaking: the 5 colours of a 5-clique are fixed), runs kissat and drat-trim.
Usage: crux_cert.py POINTS.txt T_NUM T_DEN WORKDIR [--no-drat] [--band]
--band: edges only for T^2 <= |y_i - y_j|^2 <= 1 (exact), the one-sided unit band of PAIR.md F3."""
import os as _paths_os
import sys, subprocess, os, numpy as np
lines = [l.split() for l in open(sys.argv[1]) if l.strip() and not l.startswith('#')]
DEN = int(lines[0][0].split('/')[1]); assert all(int(t.split('/')[1]) == DEN for l in lines for t in l)
Z = np.array([[int(t.split('/')[0]) for t in l] for l in lines], dtype=object)   # Python ints
TN, TD = int(sys.argv[2]), int(sys.argv[3]); W = sys.argv[4]; BAND = '--band' in sys.argv   # band: T <= |y_i - y_j| <= 1 (PAIR.md F3)
D2 = DEN * DEN
def sgn(A, B):   # sign of A + B sqrt3 (integers)
    if A >= 0 and B >= 0: return 1 if (A > 0 or B > 0) else 0
    if A <= 0 and B <= 0: return -1
    d = A * A - 3 * B * B
    if d == 0: return 0
    return (1 if A > 0 else -1) if d > 0 else (1 if B > 0 else -1)
bad = 0
for z in Z:
    z1, z2, z3, z4 = (int(v) for v in z); n2 = z1 * z1 + z2 * z2 + z3 * z3 + z4 * z4
    ok = 3 * n2 < D2 and 2 * abs(z3) <= DEN and 2 * z4 <= DEN
    # |y - P_i|^2 <= 1  <=>  2<y,P_i> - |y|^2 + 2/3 >= 0;  multiply by 6 DEN^2:
    # i=0: <y,P> = y1/sqrt3 = (y1/3) sqrt3       -> 6D2*(...) = -6 n2 + 4 D2 + (4 DEN z1) sqrt3
    # i=1: <y,P> = -(y1/6) sqrt3 + y2/2         -> -6 n2 + 4 D2 + 6 DEN z2 + (-2 DEN z1) sqrt3
    # i=2: <y,P> = -(y1/6) sqrt3 - y2/2         -> -6 n2 + 4 D2 - 6 DEN z2 + (-2 DEN z1) sqrt3
    A0 = -6 * n2 + 4 * D2
    ok = ok and sgn(A0, 4 * DEN * z1) >= 0 and sgn(A0 + 6 * DEN * z2, -2 * DEN * z1) >= 0 and sgn(A0 - 6 * DEN * z2, -2 * DEN * z1) >= 0
    bad += not ok
assert bad == 0, 'points outside the body: %d' % bad
Zi = np.array(Z, dtype=np.int64); n = len(Zi)
# exact squared distances in int64 (|coord| < 2^23 assumed): check bound
assert np.abs(Zi).max() < 2 ** 28
E = []
lhs_scale = TD * TD; rhs = TN * TN * D2   # |y_i - y_j|^2 >= T^2  <=>  TD^2 * S >= TN^2 * DEN^2 with S = sum (zi - zj)^2
for i in range(n):
    S = np.sum((Zi[i + 1:] - Zi[i]) ** 2, axis=1).astype(object)
    for k in np.flatnonzero(np.array([s * lhs_scale >= rhs and (not BAND or s <= D2) for s in S], bool)): E.append((i, i + 1 + int(k)))
# greedy 5-clique for symmetry breaking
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
k = 5; cnf = os.path.join(W, 'cruxcert.cnf'); drat = os.path.join(W, 'cruxcert.drat')
with open(cnf, 'w') as f:
    f.write('p cnf %d %d\n' % (n * k, n + k * len(E) + len(Q)))
    for v in range(n): f.write(' '.join(str(v * k + c + 1) for c in range(k)) + ' 0\n')
    for a, b in E:
        for c in range(k): f.write('-%d -%d 0\n' % (a * k + c + 1, b * k + c + 1))
    for c, q in enumerate(Q): f.write('%d 0\n' % (q * k + c + 1))
T = os.environ.get('CRUX_TOOLS', (_paths_os.environ.get('RIEMANN_PATH_1979AD439A', 'input-1979ad439a')))
print('points', n, 'edges', len(E), 'band' if BAND else 'far', 'clique', len(Q), 'membership exact OK', flush=True)
r = subprocess.run([T + '/kissat/build/kissat', '-q', cnf, drat, '--no-binary'], capture_output=True, text=True)
print('kissat', {10: 'SAT', 20: 'UNSAT'}.get(r.returncode, r.returncode), flush=True)
if r.returncode == 20 and '--no-drat' not in sys.argv:
    v = subprocess.run([T + '/drat-trim/drat-trim', cnf, drat], capture_output=True, text=True).stdout
    print([l for l in v.splitlines() if l.startswith('s ')])
