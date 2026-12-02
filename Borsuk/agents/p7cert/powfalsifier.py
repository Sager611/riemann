"""Exact admissible falsifier for power cells powd:BETA on the deep rest DR(r) (agent p7cert, DR_note.md).
Input: an adversary JSON (t5cap_adv.py, RULE=powd:BETA, NOFRAME) with contacts P, weights lam, far pair x, y in the cell of P[PART-1].
Builds X = {p_1..p_5, x, y} in Q^4 with: |p_a|^2 = R exactly (rational R in (3/8, 0.3795)), 0 = sum lam_a p_a, lam_a > 0 (exact),
all pairwise distances <= 1, |x - y| = 1 exactly, |x|^2, |y|^2 < R, x and y strictly inside the powd:BETA power cell of one contact
(|v - p_i|^2 - w_i < |v - p_j|^2 - w_j, w_a = BETA * sum_b (1 - |p_a - p_b|^2), exact), and X in DR(R): lam_min > 183/2000 and
eta_m^2 = lam_m^2 dist(p_m, conv others)^2 > H0(R)^2 = min(81/16384, R - 25105/67652) for every m (exact).
Then diam X = 1, B(0, sqrt R) is the minimal ball of X with exactly these five contacts, and the power-cell partition puts a
diametral pair in one part.   Usage: powfalsifier.py ADV.json BETA EPS DEN OUT.json [EPSC]  (EPSC: shrink of the whole picture)"""
import sys, json, math, itertools
from fractions import Fraction as Fr
import numpy as np
J = json.load(open(sys.argv[1])); BETA = Fr(sys.argv[2]); EPS = float(sys.argv[3]); DEN = int(sys.argv[4]); OUT = sys.argv[5]
EPSC = float(sys.argv[6]) if len(sys.argv) > 6 else 2e-5
z = np.array(J['z']); P = z[:20].reshape(5, 4); x = z[29:33]; y = z[33:37]; cell = J['part'] - 1; r = float(J['r'])
def wts(P):
    Q = np.sum((P[:, None] - P[None]) ** 2, 2); return float(BETA) * (np.sum(1 - Q, 1) - 1)
def slack(v, P):   # min over j != cell of power-cell slack, ball slacks
    w = wts(P); pw = np.sum((v - P) ** 2, 1) - w
    return min(min(pw[j] - pw[cell] for j in range(5) if j != cell), 1 - np.max(np.sum((v - P) ** 2, 1)), r - v @ v)
print('float: |x-y| =', np.linalg.norm(x - y), 'slack x', slack(x, P), 'slack y', slack(y, P))
# interior point of cell ∩ U
best = None
for t in np.linspace(0.0, 0.9, 91):
    zc = t * P[cell]; s = slack(zc, P)
    if best is None or s > best[0]: best = (s, zc)
zc = best[1]; print('centre slack', best[0])
x2 = (1 - EPS) * x + EPS * zc; y2 = (1 - EPS) * y + EPS * zc
print('after pull: |x-y| =', np.linalg.norm(x2 - y2), 'slack x', slack(x2, P), 'slack y', slack(y2, P))
# rational sphere |p|^2 = R0 near r
def four_squares(k):
    for a in range(math.isqrt(k), -1, -1):
        for b in range(min(a, math.isqrt(k - a * a)), -1, -1):
            for c in range(min(b, math.isqrt(k - a * a - b * b)), -1, -1):
                d2 = k - a * a - b * b - c * c; d = math.isqrt(d2)
                if d * d == d2 and d <= c: return (a, b, c, d)
P = (1 - EPSC) * P; x2 = (1 - EPSC) * x2; y2 = (1 - EPSC) * y2; zc = (1 - EPSC) * zc; r = r * (1 - EPSC) ** 2
k = int(math.floor(r * DEN * DEN)); R = Fr(k, DEN * DEN); assert Fr(3, 8) < R < Fr(3795, 10000), float(R)
N = [Fr(t, DEN) for t in four_squares(k)]; sc = math.sqrt(float(R) / r)
def rat(v, den=10 ** 12): return [Fr(round(t * den), den) for t in v]
def on_sphere(target, base, rad2):
    w = rat(np.array(target) - np.array([float(t) for t in base]))
    ww = sum(t * t for t in w); nw = sum((base[i] - ctr[i]) * w[i] for i in range(4)) if False else None
    return w
def second_point(base, centre, target):
    """rational point of the sphere through base with centre 'centre', near target: second intersection of base + t w"""
    w = rat(np.array(target) - np.array([float(t) for t in base]))
    ww = sum(t * t for t in w); nw = sum((base[i] - centre[i]) * w[i] for i in range(4))
    t = -2 * nw / ww; return [base[i] + t * w[i] for i in range(4)]
O = [Fr(0)] * 4
Pq = [second_point(N, O, sc * P[a]) for a in range(5)]
xq = rat(sc * x2); xf = np.array([float(t) for t in xq]); ytgt = xf + (sc * y2 - xf) / np.linalg.norm(sc * y2 - xf)
yq = second_point([xq[0] + 1, xq[1], xq[2], xq[3]], xq, ytgt)
# ---------------- exact checks
sq = lambda u, v: sum((u[i] - v[i]) ** 2 for i in range(4)); nrm = lambda u: sum(t * t for t in u)
X = Pq + [xq, yq]
assert all(nrm(p) == R for p in Pq), 'contacts not on the sphere'
D2 = [[sq(X[i], X[j]) for j in range(7)] for i in range(7)]
assert all(D2[i][j] <= 1 for i in range(7) for j in range(7)), 'a distance exceeds 1'
assert D2[5][6] == 1, '|x - y| != 1'
assert nrm(xq) < R and nrm(yq) < R, 'x or y not strictly inside the ball'
def solve(A, b):   # exact Gauss-Jordan
    n = len(A); M = [list(A[i]) + [b[i]] for i in range(n)]
    for c in range(n):
        p = next(i for i in range(c, n) if M[i][c] != 0); M[c], M[p] = M[p], M[c]
        for i in range(n):
            if i != c and M[i][c] != 0:
                f = M[i][c] / M[c][c]; M[i] = [M[i][j] - f * M[c][j] for j in range(n + 1)]
    return [M[i][n] / M[i][i] for i in range(n)]
lam = solve([[Pq[a][i] for a in range(5)] for i in range(4)] + [[Fr(1)] * 5], [Fr(0)] * 4 + [Fr(1)])
assert all(l > Fr(183, 2000) for l in lam), 'lambda_min <= 183/2000'
w = [BETA * sum(1 - D2[a][b] for b in range(5) if b != a) for a in range(5)]
for v in (5, 6):
    pw = [D2[v][a] - w[a] for a in range(5)]
    assert all(pw[cell] < pw[j] for j in range(5) if j != cell), 'x or y not strictly in the power cell'
def dist2_conv(p, Ts):
    best = None
    for k_ in range(1, 5):
        for S in itertools.combinations(range(4), k_):
            Y = [Ts[i] for i in S]
            if k_ == 1: cand = (sq(p, Y[0]), [Fr(1)])
            else:
                B = [[Y[i][c] - Y[0][c] for c in range(4)] for i in range(1, k_)]
                G = [[sum(B[i][c] * B[j][c] for c in range(4)) for j in range(k_ - 1)] for i in range(k_ - 1)]
                rhs = [sum(B[i][c] * (p[c] - Y[0][c]) for c in range(4)) for i in range(k_ - 1)]
                cc = solve(G, rhs)
                if any(t < 0 for t in cc) or sum(cc) > 1: continue
                pt = [Y[0][c] + sum(cc[i] * B[i][c] for i in range(k_ - 1)) for c in range(4)]
                cand = (sq(p, pt), cc)
            if best is None or cand[0] < best: best = cand[0]
    return best
H02 = min(Fr(81, 16384), R - Fr(25105, 67652))
eta2 = [lam[m] ** 2 * dist2_conv(Pq[m], [Pq[a] for a in range(5) if a != m]) for m in range(5)]
assert all(e > H02 for e in eta2), 'some eta_m <= H0(R): not in the deep rest'
print('EXACT CHECK PASSED: R =', R, '=', float(R), '; powd:%s cell of contact %d contains x, y with |x - y| = 1' % (BETA, cell + 1))
print('lambda =', [round(float(l), 5) for l in lam], ' eta =', [round(math.sqrt(float(e)), 5) for e in eta2], ' H0(R) =', round(math.sqrt(float(H02)), 5))
print('contact edges =', sorted(round(math.sqrt(float(D2[a][b])), 4) for a in range(5) for b in range(a + 1, 5)))
print('min slack x/y in the cell:', float(min(min(D2[v][a] - w[a] - D2[v][cell] + w[cell] for a in range(5) if a != cell) for v in (5, 6))))
json.dump(dict(R=str(R), beta=str(BETA), cell=cell + 1, contacts=[[str(t) for t in p] for p in Pq], x=[str(t) for t in xq], y=[str(t) for t in yq],
               lam=[str(l) for l in lam], eta2=[str(e) for e in eta2], H0sq=str(H02), src=sys.argv[1]), open(OUT, 'w'), indent=1)
