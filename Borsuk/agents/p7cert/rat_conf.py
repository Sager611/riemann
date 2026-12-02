"""Exact rational contacts near an adversary configuration (agent p7cert): contacts on the sphere |p|^2 = R (R = k/DEN^2 rational,
k = floor(r (1 - EPSC)^2 DEN^2)), via second intersections of rational lines through a rational base point.  Checks: equal norms, all
pairwise distances <= 1, 0 interior (exact barycentric lam > 0).  Usage: rat_conf.py ADV.json DEN EPSC OUT.json"""
import sys, json, math
from fractions import Fraction as Fr
import numpy as np
J = json.load(open(sys.argv[1])); DEN = int(sys.argv[2]); EPSC = float(sys.argv[3]); OUT = sys.argv[4]
z = np.array(J['z']); P = z[:20].reshape(5, 4) * (1 - EPSC); r = float(np.mean(np.sum(P ** 2, 1)))
def four_squares(k):
    for a in range(math.isqrt(k), -1, -1):
        for b in range(min(a, math.isqrt(k - a * a)), -1, -1):
            for c in range(min(b, math.isqrt(k - a * a - b * b)), -1, -1):
                d2 = k - a * a - b * b - c * c; d = math.isqrt(d2)
                if d * d == d2 and d <= c: return (a, b, c, d)
k = int(math.floor(r * DEN * DEN)); R = Fr(k, DEN * DEN); N = [Fr(t, DEN) for t in four_squares(k)]; sc = math.sqrt(float(R) / r)
def rat(v, den=10 ** 12): return [Fr(round(t * den), den) for t in v]
def second_point(base, target):
    w = rat(np.array(target) - np.array([float(t) for t in base])); ww = sum(t * t for t in w); nw = sum(base[i] * w[i] for i in range(4))
    t = -2 * nw / ww; return [base[i] + t * w[i] for i in range(4)]
Pq = [second_point(N, sc * P[a]) for a in range(5)]
assert all(sum(t * t for t in p) == R for p in Pq)
assert all(sum((Pq[a][i] - Pq[b][i]) ** 2 for i in range(4)) <= 1 for a in range(5) for b in range(a + 1, 5))
M = [[Pq[a][i] for a in range(5)] + [Fr(0)] for i in range(4)] + [[Fr(1)] * 5 + [Fr(1)]]
for c in range(5):
    p = next(i for i in range(c, 5) if M[i][c] != 0); M[c], M[p] = M[p], M[c]
    for i in range(5):
        if i != c and M[i][c] != 0:
            f = M[i][c] / M[c][c]; M[i] = [M[i][j] - f * M[c][j] for j in range(6)]
lam = [M[i][5] / M[i][i] for i in range(5)]; assert all(l > 0 for l in lam)
json.dump(dict(R=str(R), contacts=[[str(t) for t in p] for p in Pq], lam=[str(l) for l in lam], src=sys.argv[1]), open(OUT, 'w'), indent=1)
print('R', R, float(R), 'lam', [round(float(l), 4) for l in lam])
