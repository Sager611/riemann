"""Independent exact verifier for powfals_DR.json (agent p7cert).  Fractions only; re-derives everything from the 7 points.
Checks: R in (3/8, 0.3795); |p_a|^2 = R; all pairwise distances <= 1 with |x - y| = 1; |x|^2, |y|^2 < R; barycentric lam of 0 > 183/2000;
eta_m^2 = lam_m^2 dist(p_m, conv others)^2 > min(81/16384, R - 25105/67652) (distance to the hull via all 15 faces, exact);
x, y strictly in the power cell of contact CELL with weights w_a = beta * sum_{b != a} (1 - |p_a - p_b|^2)."""
import json, itertools, sys
from fractions import Fraction as F
J = json.load(open(sys.argv[1] if len(sys.argv) > 1 else 'Borsuk/agents/p7cert/powfals_DR.json'))
R = F(J['R']); beta = F(J['beta']); c = J['cell'] - 1
P = [[F(t) for t in p] for p in J['contacts']]; x = [F(t) for t in J['x']]; y = [F(t) for t in J['y']]
d2 = lambda u, v: sum((u[i] - v[i]) ** 2 for i in range(4))
X = P + [x, y]
ok = F(3, 8) < R < F(3795, 10000)
ok &= all(d2(p, [0] * 4) == R for p in P)
ok &= all(d2(X[i], X[j]) <= 1 for i in range(7) for j in range(i + 1, 7)) and d2(x, y) == 1
ok &= d2(x, [0] * 4) < R and d2(y, [0] * 4) < R
# lam: solve sum lam_a p_a = 0, sum lam = 1 by Cramer on the 5x5 system
def det(M):
    M = [r[:] for r in M]; n = len(M); s = F(1)
    for i in range(n):
        p = next((k for k in range(i, n) if M[k][i] != 0), None)
        if p is None: return F(0)
        if p != i: M[i], M[p] = M[p], M[i]; s = -s
        s *= M[i][i]
        for k in range(i + 1, n):
            f = M[k][i] / M[i][i]; M[k] = [M[k][j] - f * M[i][j] for j in range(n)]
    return s
A = [[P[a][i] for a in range(5)] for i in range(4)] + [[F(1)] * 5]; b = [F(0)] * 4 + [F(1)]; dA = det(A)
ok &= dA != 0   # contacts affinely independent (augmented 5x5 matrix nonsingular)
lam = [det([[b[i] if j == a else A[i][j] for j in range(5)] for i in range(5)]) / dA for a in range(5)]
ok &= all(l > F(183, 2000) for l in lam) and sum(lam) == 1
ok &= all(sum(lam[a] * P[a][i] for a in range(5)) == 0 for i in range(4))
def dist2_hull(p, T):   # min over faces of the distance to the affine hull when the foot lies in the face (Gram/Cramer)
    best = None
    for k in range(1, 5):
        for S in itertools.combinations(range(4), k):
            Y = [T[i] for i in S]
            if k == 1: cand = d2(p, Y[0])
            else:
                B = [[Y[i][j] - Y[0][j] for j in range(4)] for i in range(1, k)]
                G = [[sum(B[i][t] * B[j][t] for t in range(4)) for j in range(k - 1)] for i in range(k - 1)]
                h = [sum(B[i][t] * (p[t] - Y[0][t]) for t in range(4)) for i in range(k - 1)]
                dG = det(G); cc = [det([[h[i] if j == col else G[i][j] for j in range(k - 1)] for i in range(k - 1)]) / dG for col in range(k - 1)]
                if any(t < 0 for t in cc) or sum(cc) > 1: continue
                foot = [Y[0][t] + sum(cc[i] * B[i][t] for i in range(k - 1)) for t in range(4)]; cand = d2(p, foot)
            best = cand if best is None or cand < best else best
    return best
H02 = min(F(81, 16384), R - F(25105, 67652))
eta2 = [lam[m] ** 2 * dist2_hull(P[m], [P[a] for a in range(5) if a != m]) for m in range(5)]
ok &= all(e > H02 for e in eta2)
w = [beta * sum(1 - d2(P[a], P[b]) for b in range(5) if b != a) for a in range(5)]
for v in (x, y):
    pw = [d2(v, P[a]) - w[a] for a in range(5)]
    ok &= all(pw[c] < pw[j] for j in range(5) if j != c)
print('VERIFIED' if ok else 'FAILED', '| det =', float(dA), '| R =', R, '| lam =', [round(float(l), 4) for l in lam], '| eta =', [round(float(e) ** 0.5, 4) for e in eta2],
      '| H0 =', round(float(H02) ** 0.5, 5))
