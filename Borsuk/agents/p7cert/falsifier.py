"""Exact falsifier for contact cells below the P7 threshold (p7cert, goal 3).
Builds a 7-point set X = {p_1..p_5, x, y} in Q^4 with: |p_a|^2 = r (exact, rational r < r* = 0.3830014),
0 = sum lam_a p_a with all lam_a > 0 (exact), all pairwise distances <= 1 and |x - y| = 1 exactly, |x|^2, |y|^2 <= r,
and x, y in the nearest-contact cell of p_1.  So diam X = 1, the smallest enclosing ball of X is B(0, sqrt r) with these 5
contacts, and the contact-cell partition puts a diametral pair into one part.
Usage: falsifier.py S_SHORT ETA ETA2 DEN"""
import sys, itertools, math, json
from fractions import Fraction as Fr
import numpy as np
sys.path.insert(0, 'Borsuk/agents/p7cert')
from cellgeo import pos_from_edges2, cell_data, family_edges, tau
s_short = float(sys.argv[1]); eta = float(sys.argv[2]); eta2 = float(sys.argv[3]); DEN = int(sys.argv[4])
P, lam, r = pos_from_edges2(family_edges(s_short))
# cell of label 0 (a high-weight contact not on the short edge 1-4)
M, l4, rr, oth = cell_data(P, 0)
best = None
for S in itertools.product((0, 1), repeat=4):
    for T in itertools.product((0, 1), repeat=4):
        a = np.array(S, float); b = np.array(T, float)
        A = tau(M, l4, rr, a) * a; B = tau(M, l4, rr, b) * b
        d = A - B; v = d @ M @ d
        if best is None or v > best[0]: best = (v, A, B)
v, A, B = best
e = P[oth] - P[0]                      # rows e_j
Mv = np.linalg.inv(e @ e.T) @ e        # rows: dual vectors v_j (<v_j, e_k> = delta)
x = A @ Mv; y = B @ Mv                 # x - o = -sum a_j v_j with a_j = <x, p_1 - p_j> = -<x, e_j>  => x = sum a_j v_j * (-1) * (-1)?
# a_j = <x, p_0 - p_j> = -<x, e_j>; x = -sum a_j v_j  (since <-sum a v, e_k> = -a_k)
x = -A @ Mv; y = -B @ Mv
print('float: r', r, 'cell diameter', math.sqrt(v), '|x-y|', np.linalg.norm(x - y), '|x|^2', x @ x, '|y|^2', y @ y)
# strictness: scale contacts by (1 - eta), pull x, y toward z = 0.3 p_0 by eta2
P2 = (1 - eta) * P; r2 = r * (1 - eta) ** 2
z = 0.3 * P2[0]
x2 = (1 - eta2) * x * (1 - eta) + eta2 * z; y2 = (1 - eta2) * y * (1 - eta) + eta2 * z
def report(Pc, xc, yc, rc):
    d = [np.linalg.norm(Pc[a] - Pc[b]) for a in range(5) for b in range(a + 1, 5)]
    dx = np.linalg.norm(xc - Pc, axis=1); dy = np.linalg.norm(yc - Pc, axis=1)
    print('  max edge', max(d), 'max |x-p|', dx.max(), 'max |y-p|', dy.max(), '|x-y|', np.linalg.norm(xc - yc),
          '|x|^2/r', xc @ xc / rc, '|y|^2/r', yc @ yc / rc, 'cell x', dx[0] - dx[1:].min(), 'cell y', dy[0] - dy[1:].min())
report(P2, x2, y2, r2)
# rational sphere |p|^2 = R: pick R = k/DEN^2 near r2 with k a sum of 4 squares, base point N
k = int(round(r2 * DEN * DEN))
def four_squares(k):
    for a in range(int(math.isqrt(k)), -1, -1):
        for b in range(min(a, int(math.isqrt(k - a * a))), -1, -1):
            for c in range(min(b, int(math.isqrt(k - a * a - b * b))), -1, -1):
                d2 = k - a * a - b * b - c * c; d = math.isqrt(d2)
                if d * d == d2 and d <= c: return (a, b, c, d)
a4 = four_squares(k); R = Fr(k, DEN * DEN); N = [Fr(t, DEN) for t in a4]
scale = math.sqrt(float(R) / r2)
def rat(v, den=10 ** 9): return [Fr(round(t * den), den) for t in v]
def on_sphere(target):
    """rational point of |p|^2 = R near target (on the sphere after scaling): second intersection of the line N + t w"""
    w = rat(np.array(target) - np.array([float(t) for t in N]))
    ww = sum(t * t for t in w); nw = sum(N[i] * w[i] for i in range(4))
    t = -2 * nw / ww
    return [N[i] + t * w[i] for i in range(4)]
Pq = [on_sphere(scale * P2[a]) for a in range(5)]
xq = rat(scale * x2); yq0 = scale * y2
# y on the unit sphere around x: target x + (y - x)/|y - x|, rational point via base point x + e_1
xf = np.array([float(t) for t in xq]); tgt = xf + (yq0 - xf) / np.linalg.norm(yq0 - xf)
N2 = [xq[0] + 1, xq[1], xq[2], xq[3]]
w = rat(tgt - np.array([float(t) for t in N2])); ww = sum(t * t for t in w); nw = sum((N2[i] - xq[i]) * w[i] for i in range(4))
tt = -2 * nw / ww; yq = [N2[i] + tt * w[i] for i in range(4)]
# exact checks
sq = lambda u, v: sum((u[i] - v[i]) ** 2 for i in range(4))
nrm = lambda u: sum(t * t for t in u)
X = Pq + [xq, yq]
assert all(nrm(p) == R for p in Pq), 'contacts not on the sphere'
D2 = [[sq(X[i], X[j]) for j in range(7)] for i in range(7)]
assert all(D2[i][j] <= 1 for i in range(7) for j in range(7)), 'a distance exceeds 1'
assert D2[5][6] == 1, '|x - y| != 1'
assert nrm(xq) <= R and nrm(yq) <= R, 'x or y outside the ball'
assert all(D2[5][0] <= D2[5][a] for a in range(1, 5)) and all(D2[6][0] <= D2[6][a] for a in range(1, 5)), 'x or y not in cell 1'
# barycentric coordinates of 0: sum lam p = 0, sum lam = 1 (exact Gauss)
Am = [[Pq[a][i] for a in range(5)] for i in range(4)] + [[Fr(1)] * 5]; bv = [Fr(0)] * 4 + [Fr(1)]
n = 5; Mx = [row[:] + [bv[i]] for i, row in enumerate(Am)]
for c in range(n):
    p = next(i for i in range(c, n) if Mx[i][c] != 0); Mx[c], Mx[p] = Mx[p], Mx[c]
    for i in range(n):
        if i != c and Mx[i][c] != 0:
            f = Mx[i][c] / Mx[c][c]; Mx[i] = [Mx[i][j] - f * Mx[c][j] for j in range(n + 1)]
lamq = [Mx[i][n] / Mx[i][i] for i in range(n)]
assert all(l > 0 for l in lamq), 'origin not interior'
print('EXACT CHECK PASSED: r =', R, '=', float(R), '(3/8 < r < r* = 0.3830014:', Fr(3, 8) < R < Fr(3830014, 10 ** 7), ')')
print('lambda =', [float(l) for l in lamq])
print('distances^2 (float):', [[round(float(D2[i][j]), 5) for j in range(7)] for i in range(7)])
out = dict(r=str(R), contacts=[[str(t) for t in p] for p in Pq], x=[str(t) for t in xq], y=[str(t) for t in yq], lam=[str(l) for l in lamq])
json.dump(out, open('Borsuk/agents/p7cert/falsifier_points.json', 'w'), indent=1)
