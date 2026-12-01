#!/usr/bin/env python3
"""crux_cert.py - exact barrier certificate for the type-3 crux body (agent crux).

Body: Omega = B(0, 1/sqrt3) cap_i B(P_i, 1) cap {|x3| <= 1/2, x4 <= 1/2},  P_i = (cos t_i, sin t_i, 0, 0)/sqrt3,
t_i = 0, 120, 240 degrees (unit equilateral contact triangle on a great circle of the circumsphere, r = 1/3).
Input: rational points (one per line, 4 fractions "a/b").  Checks, all exact:
  |y|^2 < 1/3, |y3| <= 1/2, y4 <= 1/2 (rational), |y - P_i|^2 <= 1 (sign of a + b*sqrt3 by integer arithmetic),
  squared distances (rational) against T^2; writes the far-graph 5-colouring CNF; kissat; drat-trim.
Usage: crux_cert.py POINTS.txt T_NUM T_DEN [WORKDIR]"""
import sys, subprocess, os
from fractions import Fraction as Fr
pts = [tuple(Fr(c) for c in line.split()) for line in open(sys.argv[1]) if line.strip() and not line.startswith('#')]
T2 = Fr(int(sys.argv[2]), int(sys.argv[3])) ** 2
W = sys.argv[4] if len(sys.argv) > 4 else '/tmp'

def sign_a_b3(a, b):
    """sign of a + b*sqrt(3) for rationals a, b (exact)"""
    if a >= 0 and b >= 0: return (a > 0 or b > 0) and 1 or 0
    if a <= 0 and b <= 0: return -1 if (a < 0 or b < 0) else 0
    # opposite signs: compare a^2 with 3 b^2
    d = a * a - 3 * b * b
    if d == 0: return 0
    return (1 if a > 0 else -1) if d > 0 else (1 if b > 0 else -1)

def in_unit_ball_of_P(y, i):
    # |y - P_i|^2 = |y|^2 - 2<y, P_i> + 1/3 <= 1  <=>  2<y, P_i> - |y|^2 + 2/3 >= 0
    # sqrt3 * <y, P_i> = y1 cos t_i + y2 sin t_i  with cos, sin in {1, 0}, {-1/2, sqrt3/2}, {-1/2, -sqrt3/2}
    n2 = sum(c * c for c in y)
    if i == 0:   # <y,P> = y1/sqrt3 = (y1/3) sqrt3
        a, b = -n2 + Fr(2, 3), Fr(2, 3) * y[0]
    elif i == 1:  # <y,P> = (-y1/2)/sqrt3 + y2/2 = -(y1/6) sqrt3 + y2/2
        a, b = -n2 + Fr(2, 3) + y[1], -Fr(1, 3) * y[0]
    else:         # <y,P> = -(y1/6) sqrt3 - y2/2
        a, b = -n2 + Fr(2, 3) - y[1], -Fr(1, 3) * y[0]
    return sign_a_b3(a, b) >= 0

bad = 0
for y in pts:
    ok = sum(c * c for c in y) < Fr(1, 3) and abs(y[2]) <= Fr(1, 2) and y[3] <= Fr(1, 2) and all(in_unit_ball_of_P(y, i) for i in range(3))
    bad += not ok
assert bad == 0, 'points outside the body: %d' % bad
n = len(pts); k = 5; E = []
for i in range(n):
    yi = pts[i]
    for j in range(i + 1, n):
        if sum((a - b) ** 2 for a, b in zip(yi, pts[j])) >= T2: E.append((i, j))
cnf = os.path.join(W, 'cruxcert.cnf'); drat = os.path.join(W, 'cruxcert.drat')
with open(cnf, 'w') as f:
    f.write('p cnf %d %d\n' % (n * k, n + k * len(E)))
    for v in range(n): f.write(' '.join(str(v * k + c + 1) for c in range(k)) + ' 0\n')
    for i, j in E:
        for c in range(k): f.write('-%d -%d 0\n' % (i * k + c + 1, j * k + c + 1))
T = 'Borsuk/.scratch/tools'
r = subprocess.run([T + '/kissat/build/kissat', '-q', cnf, drat, '--no-binary'], capture_output=True, text=True)
print('points', n, 'edges', len(E), 'all inside (exact)', 'kissat', {10: 'SAT', 20: 'UNSAT'}.get(r.returncode, r.returncode), flush=True)
if r.returncode == 20 and '--no-drat' not in sys.argv:
    v = subprocess.run([T + '/drat-trim/drat-trim', cnf, drat], capture_output=True, text=True).stdout
    print([l for l in v.splitlines() if l.startswith('s ')])
