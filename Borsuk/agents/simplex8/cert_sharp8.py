#!/usr/bin/env python3
r"""simplex8 — Lemma B (sharpness) exact check, n = 8, barycentric coordinates (sum-zero tangent space).
Cell i = 0, S = {0,1,2,3,4}, T = {0} ∪ S^c = {0,5,6,7,8}.  At lam_T the active constraints of C_0 ∩ Omega are
spheres |x - v_j| <= 1 for j in S\{0} (outward normal lam_T - e_j) and cells lam_m <= lam_0 for m in T\{0} (normal e_m - e_0).
Checks: the 8 normals are linearly independent and lam_T - lam_S = sum alpha_j (lam_T - e_j) + sum beta_m (e_m - e_0)
with all alpha, beta > 0 (exact).  Then <lam_T - lam_S, u> <= -c|u| on the tangent cone (simplicial, 'interior normal')."""
from fractions import Fraction as Fr
import itertools, json
N = 9
S = [0, 1, 2, 3, 4]; T = [0, 5, 6, 7, 8]
lamS = [Fr(1, 3) if i in S else Fr(-1, 6) for i in range(N)]
lamT = [Fr(1, 3) if i in T else Fr(-1, 6) for i in range(N)]
def e(i): return [Fr(1) if k == i else Fr(0) for k in range(N)]
def sub(a, b): return [x - y for x, y in zip(a, b)]
normals = [sub(lamT, e(j)) for j in S if j != 0] + [sub(e(m), e(0)) for m in T if m != 0]
target = sub(lamT, lamS)
# active-constraint check
assert all(sum(x * x for x in sub(lamT, e(j))) == 2 for j in S if j != 0)          # |x - v_j| = 1  <=> |lam - e_j|^2 = 2
assert all(lamT[m] == lamT[0] for m in T)
# solve normals^T coef = target (9 equations, 8 unknowns) by exact Gaussian elimination
M = [[normals[k][r] for k in range(8)] + [target[r]] for r in range(N)]
rows = len(M); piv = []; r0 = 0
for c in range(8):
    p = next((r for r in range(r0, rows) if M[r][c] != 0), None)
    if p is None: continue
    M[r0], M[p] = M[p], M[r0]
    M[r0] = [x / M[r0][c] for x in M[r0]]
    for r in range(rows):
        if r != r0 and M[r][c] != 0:
            f = M[r][c]; M[r] = [x - f * y for x, y in zip(M[r], M[r0])]
    piv.append(c); r0 += 1
rank = len(piv)
consistent = all(all(x == 0 for x in M[r][:8]) <= (M[r][8] == 0) for r in range(rank, rows))
coef = [M[i][8] for i in range(rank)]
print(json.dumps({'rank_of_8_normals': rank, 'consistent': consistent, 'alpha (spheres j=1..4)': [str(x) for x in coef[:4]],
                  'beta (cells m=5..8)': [str(x) for x in coef[4:]], 'all_positive': all(x > 0 for x in coef)}))
# distances check
d2 = sum(x * x for x in target) / 2
print(json.dumps({'|x_S - x_T|^2': str(d2)}))
import sys
sys.exit(0 if (rank == 8 and consistent and all(x > 0 for x in coef) and d2 == 1) else 1)   # fail-closed
