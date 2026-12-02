"""falsify5.py — exact admissible falsifier for a contact rule at a five-contact configuration (agent low5).
Rules: cc (contact/Voronoi cells), powd:BETA (power cells, w_a = BETA * sum_b (1 - |p_a - p_b|^2)).
Builds X = {p_1..p_5, x, y} ⊂ Q^4 with |p_a|^2 = R (rational), all distances <= 1, |x - y| = 1 exactly, |x|^2, |y|^2 < R,
x, y strictly inside the cell of one contact, 0 = sum lam_a p_a with lam_a > 0 (exact). Then X is admissible for Open5
(compact, diam 1, smallest ball B(0, sqrt R) with exactly the five contacts, o interior to their simplex, so no 3-/4-contact
representation) and the rule puts a diametral pair into one part.
Usage: falsify5.py CONF.json RULE OUT.json [DEN=4096] [EPS=1e-3]   (CONF.json: {"r":..., "P": 5x4})"""
import sys, json, math, itertools
from fractions import Fraction as Fr
import numpy as np
sys.path.insert(0, '.')
from fd import cells_diam2
J = json.load(open(sys.argv[1])); RULE = sys.argv[2]; OUT = sys.argv[3]
DEN = int(sys.argv[4]) if len(sys.argv) > 4 else 4096; EPS = float(sys.argv[5]) if len(sys.argv) > 5 else 1e-3
P = np.array(J['P'], float); r = float(J['r'])
def weights(Pm, beta):     # works for floats and Fractions
    n = len(Pm); return [beta * sum(1 - sum((Pm[a][c] - Pm[b][c]) ** 2 for c in range(4)) for b in range(n) if b != a) for a in range(n)]
def cells_float(Pm):
    if RULE == 'cc': w = [0.0] * 5
    else: w = weights(Pm, float(RULE.split(':')[1]))
    Hs = []
    for i in range(5):
        A = np.array([Pm[j] - Pm[i] for j in range(5) if j != i]); b = np.array([(w[i] - w[j]) / 2 for j in range(5) if j != i]); Hs.append((A, b))
    return Hs
w, xp, xm = cells_diam2(P, r, cells_float(P), nstart=32, iters=40, seed=5)
cell = int(np.argmax(w)); x, y = xp[cell], xm[cell]
print('float: cell', cell, 'diam', w[cell])
assert w[cell] > 1 + 2 * EPS, 'no margin for a falsifier'
def slack(v, Pm, rr):
    A, b = cells_float(Pm)[cell]
    return min((b - A @ v).min(), 1 - np.max(np.sum((v - Pm) ** 2, 1)), rr - v @ v)
# shorten to a unit pair inside the convex cell, then pull towards an interior point
y = x + (y - x) / np.linalg.norm(y - x) * (1 + EPS)
best = None
for t in np.linspace(0.0, 0.95, 96):
    zc = t * P[cell]; s = slack(zc, P, r)
    if best is None or s > best[0]: best = (s, zc)
zc = best[1]
lo, hi = 0.0, 0.5
x2 = x; y2 = y
for k in range(60):          # largest pull with |x2 - y2| >= 1 + EPS/2
    m = (lo + hi) / 2; xa = (1 - m) * x + m * zc; ya = (1 - m) * y + m * zc
    if np.linalg.norm(xa - ya) >= 1 + EPS / 2: lo = m; x2, y2 = xa, ya
    else: hi = m
print('pulled: |x-y|', np.linalg.norm(x2 - y2), 'slack x', slack(x2, P, r), 'slack y', slack(y2, P, r))
def four_squares(k):
    for a in range(math.isqrt(k), -1, -1):
        for b in range(min(a, math.isqrt(k - a * a)), -1, -1):
            for c in range(min(b, math.isqrt(k - a * a - b * b)), -1, -1):
                d2 = k - a * a - b * b - c * c; d = math.isqrt(d2)
                if d * d == d2 and d <= c: return (a, b, c, d)
k = int(round(r * DEN * DEN)); R = Fr(k, DEN * DEN)
N = [Fr(t, DEN) for t in four_squares(k)]; sc = math.sqrt(float(R) / r)
def rat(v, den=10 ** 12): return [Fr(round(float(t) * den), den) for t in v]
def second_point(base, centre, target):
    w_ = rat(np.array(target, float) - np.array([float(t) for t in base]))
    ww = sum(t * t for t in w_); nw = sum((base[i] - centre[i]) * w_[i] for i in range(4))
    t = -2 * nw / ww; return [base[i] + t * w_[i] for i in range(4)]
O = [Fr(0)] * 4
Pq = [second_point(N, O, sc * P[a]) for a in range(5)]
xq = rat(sc * x2); xf = np.array([float(t) for t in xq]); ytgt = xf + (sc * y2 - xf) / np.linalg.norm(sc * y2 - xf)
yq = second_point([xq[0] + 1, xq[1], xq[2], xq[3]], xq, ytgt)
sq = lambda u, v: sum((u[i] - v[i]) ** 2 for i in range(4)); nrm = lambda u: sum(t * t for t in u)
X = Pq + [xq, yq]
assert all(nrm(p) == R for p in Pq), 'contacts not on the sphere'
D2 = [[sq(X[i], X[j]) for j in range(7)] for i in range(7)]
bad = [(i, j, float(D2[i][j])) for i in range(7) for j in range(7) if D2[i][j] > 1]
assert not bad, ('a distance exceeds 1', bad)
assert D2[5][6] == 1, '|x - y| != 1'
assert nrm(xq) < R and nrm(yq) < R, 'x or y not strictly inside the ball'
def solve(A, b):
    n = len(A); M = [list(A[i]) + [b[i]] for i in range(n)]
    for c in range(n):
        p = next(i for i in range(c, n) if M[i][c] != 0); M[c], M[p] = M[p], M[c]
        for i in range(n):
            if i != c and M[i][c] != 0:
                f = M[i][c] / M[c][c]; M[i] = [M[i][j] - f * M[c][j] for j in range(n + 1)]
    return [M[i][n] / M[i][i] for i in range(n)]
lam = solve([[Pq[a][i] for a in range(5)] for i in range(4)] + [[Fr(1)] * 5], [Fr(0)] * 4 + [Fr(1)])
assert all(l > 0 for l in lam), 'centre not interior'
wq = [Fr(0)] * 5 if RULE == 'cc' else weights(Pq, Fr(RULE.split(':')[1]))
for v in (5, 6):
    pw = [D2[v][a] - wq[a] for a in range(5)]
    assert all(pw[cell] < pw[j] for j in range(5) if j != cell), 'x or y not strictly in the cell'
assert Fr(3, 10) <= R <= Fr(3, 8), 'R outside [3/10, 3/8]'
# distance of o = 0 to the boundary of the contact simplex (exact squared, via faces)
def dist2_boundary(Pm):
    best = None
    for kk in (2, 3, 4):
        for F in itertools.combinations(range(5), kk):
            Y = [Pm[i] for i in F]
            G = [[2 * sum(Y[i][c] * Y[j][c] for c in range(4)) for j in range(kk)] + [Fr(1)] for i in range(kk)] + [[Fr(1)] * kk + [Fr(0)]]
            mu = solve(G, [Fr(0)] * kk + [Fr(1)])[:kk]
            if min(mu) < 0: continue
            pt = [sum(mu[i] * Y[i][c] for i in range(kk)) for c in range(4)]; d2 = nrm(pt)
            if best is None or d2 < best: best = d2
    return best
d2b = dist2_boundary(Pq)
print('EXACT CHECK PASSED: R =', R, '=', float(R), '; rule', RULE, 'cell of contact', cell + 1, 'contains x, y with |x - y| = 1')
print('lambda =', [round(float(l), 5) for l in lam], ' dist(o, boundary) =', round(math.sqrt(float(d2b)), 5))
print('contact edges =', sorted(round(math.sqrt(float(D2[a][b])), 4) for a in range(5) for b in range(a + 1, 5)))
json.dump(dict(R=str(R), rule=RULE, cell=cell + 1, contacts=[[str(t) for t in p] for p in Pq], x=[str(t) for t in xq], y=[str(t) for t in yq],
               lam=[str(l) for l in lam], dist2_boundary=str(d2b), src=sys.argv[1]), open(OUT, 'w'), indent=1)
