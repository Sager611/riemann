#!/usr/bin/env python3
"""simplex8 audit (independent code): exact check of p7cert's falsifier (falsifier_points.json).
Checks, in exact rational arithmetic: contacts on |p|^2 = r; affine independence and barycentric weights of 0 (own Gauss);
all 21 squared distances <= 1, |x - y|^2 = 1; |x|^2, |y|^2 < r strictly (so the contact set is exactly the 5 p's and the
smallest enclosing ball is B(0, sqrt r)); x, y in the closed nearest-contact cell of p_1 (with margins); 3/8 < r < 0.384."""
import json, sys
from fractions import Fraction as F
D = json.load(open(sys.argv[1] if len(sys.argv) > 1 else 'Borsuk/agents/p7cert/falsifier_points.json'))
r = F(D['r']); P = [[F(t) for t in p] for p in D['contacts']]; x = [F(t) for t in D['x']]; y = [F(t) for t in D['y']]
dot = lambda u, v: sum(a * b for a, b in zip(u, v)); sub = lambda u, v: [a - b for a, b in zip(u, v)]
d2 = lambda u, v: dot(sub(u, v), sub(u, v))
res = {}
res['contacts_on_sphere'] = all(dot(p, p) == r for p in P)
# barycentric weights of 0: solve [P^T; 1] lam = [0; 1] by own fraction Gauss-Jordan with full pivot search
A = [[P[a][i] for a in range(5)] + [F(0)] for i in range(4)] + [[F(1)] * 5 + [F(1)]]
n = 5; rank = 0
for c in range(n):
    piv = next((i for i in range(rank, n) if A[i][c] != 0), None)
    if piv is None: continue
    A[rank], A[piv] = A[piv], A[rank]
    pv = A[rank][c]; A[rank] = [v / pv for v in A[rank]]
    for i in range(n):
        if i != rank and A[i][c] != 0:
            f = A[i][c]; A[i] = [a - f * b for a, b in zip(A[i], A[rank])]
    rank += 1
res['affinely_independent'] = rank == 5
lam = [A[i][5] for i in range(5)]
res['lambda_positive'] = all(l > 0 for l in lam)
res['lambda_matches_json'] = lam == [F(t) for t in D['lam']]
res['sum_lam_p_is_0'] = all(sum(lam[a] * P[a][i] for a in range(5)) == 0 for i in range(4)) and sum(lam) == 1
X = P + [x, y]
M2 = [[d2(X[i], X[j]) for j in range(7)] for i in range(7)]
res['all_dist_le_1'] = all(M2[i][j] <= 1 for i in range(7) for j in range(7))
res['xy_dist_eq_1'] = M2[5][6] == 1
res['x_inside_strict'] = dot(x, x) < r; res['y_inside_strict'] = dot(y, y) < r
res['x_in_cell1'] = all(M2[5][0] <= M2[5][a] for a in range(1, 5)); res['y_in_cell1'] = all(M2[6][0] <= M2[6][a] for a in range(1, 5))
res['r_window'] = F(3, 8) < r < F(384, 1000)
ok = all(res.values())
print(json.dumps(res))
print('margins: |x|^2/r = %.6f, |y|^2/r = %.6f, cell slack x = %.3e, y = %.3e, max contact edge^2 = %.6f, min lambda = %.4f' % (
    float(dot(x, x) / r), float(dot(y, y) / r), float(min(M2[5][a] - M2[5][0] for a in range(1, 5))),
    float(min(M2[6][a] - M2[6][0] for a in range(1, 5))), float(max(M2[a][b] for a in range(5) for b in range(a + 1, 5))), float(min(lam))))
print('other unit pairs:', [(i, j) for i in range(7) for j in range(i + 1, 7) if M2[i][j] == 1])
print('FALSIFIER EXACT CHECK:', 'PASSED' if ok else 'FAILED')
sys.exit(0 if ok else 1)
