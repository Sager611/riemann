"""petersen15.py — exact check of the 15-point set K_c (agent low5): regular contacts p_a = c (e_a - 1/5 * 1) and the ten points
z_jk = -(1/2)(e_j + e_k - (2/5) * 1) in the hyperplane {sum = 0} of R^5 (isometric to R^4; rational points). Checks (Fractions) for ONE rational c > 0: |p_a|^2 = r = 4c^2/5,
all distances <= 1, |z_jk - z_lm| = 1 exactly for disjoint pairs (Petersen graph), |z|^2 = 3/10 < r, z_jk equidistant from the
three contacts p_c (c not in {j,k}) and strictly farther from p_j, p_k. Then for EVERY weight vector w, the closed power cell of a
contact s with w_s = max w contains the six points z_jk with s not in {j,k}, among them three Petersen pairs: no closed-cell
power diagram of the contacts splits K_c (any weights, chosen after seeing K). Valid range (reviewer): 0 < c <= (sqrt65 - 3)/8, i.e.
3/10 < r <= (37 - 3 sqrt65)/40 = 0.32033...; overlapping pairs are at squared distance exactly 1/2. Usage: petersen15.py c (e.g. 5/8)"""
import sys, itertools
from fractions import Fraction as Fr
c = Fr(sys.argv[1]) if len(sys.argv) > 1 else Fr(5, 8)
assert c > 0, 'c must be positive (for c < 0 the nearest contacts of z_jk are p_j, p_k and closed contact cells split K)'
e = lambda i: [Fr(int(t == i)) for t in range(5)]
one = [Fr(1)] * 5
P = [[c * (e(a)[t] - Fr(1, 5)) for t in range(5)] for a in range(5)]
Vp = list(itertools.combinations(range(5), 2))
Z = [[-Fr(1, 2) * (e(j)[t] + e(k)[t] - Fr(2, 5)) for t in range(5)] for j, k in Vp]
d2 = lambda u, v: sum((a - b) ** 2 for a, b in zip(u, v))
r = Fr(4, 5) * c * c
ok = all(sum(t for t in p) == 0 for p in P + Z)                       # all in the hyperplane sum = 0
ok &= all(d2(p, [Fr(0)] * 5) == r for p in P)
ok &= Fr(3, 10) < r <= Fr(3, 8)
X = P + Z
ok &= all(d2(X[i], X[j]) <= 1 for i in range(15) for j in range(i + 1, 15))
pet = [(i, j) for i in range(10) for j in range(i + 1, 10) if not set(Vp[i]) & set(Vp[j])]
ok &= len(pet) == 15 and all(d2(Z[i], Z[j]) == 1 for i, j in pet)
# converse: overlapping pairs are at squared distance exactly 1/2 (|z_A - z_B|^2 = 1 - |A ∩ B|/2), so the unit pairs among the z's are exactly the Petersen edges
ok &= all(d2(Z[i], Z[j]) == Fr(1, 2) for i in range(10) for j in range(i + 1, 10) if (i, j) not in pet)
ok &= all(d2(z, [Fr(0)] * 5) == Fr(3, 10) for z in Z)
for i, (j, k) in enumerate(Vp):
    others = [a for a in range(5) if a not in (j, k)]
    dd = [d2(Z[i], P[a]) for a in range(5)]
    ok &= dd[others[0]] == dd[others[1]] == dd[others[2]] and dd[j] > dd[others[0]] and dd[k] > dd[others[0]]
# centre: 0 = (1/5) sum p_a (weights 1/5 > 0); the contacts are affinely independent (Gram of differences has full rank 4)
G = [[sum((P[a][t] - P[4][t]) * (P[b][t] - P[4][t]) for t in range(5)) for b in range(4)] for a in range(4)]
def det(M):
    M = [row[:] for row in M]; n = len(M); dt = Fr(1)
    for col in range(n):
        piv = next((i for i in range(col, n) if M[i][col] != 0), None)
        if piv is None: return Fr(0)
        if piv != col: M[col], M[piv] = M[piv], M[col]; dt = -dt
        dt *= M[col][col]
        for i in range(col + 1, n):
            f = M[i][col] / M[col][col]; M[i] = [M[i][t] - f * M[col][t] for t in range(n)]
    return dt
ok &= det(G) != 0 and all(sum(P[a][t] for a in range(5)) == 0 for t in range(5))
print('c =', c, ' r =', r, '=', float(r), ' max contact-point distance^2 =', float(max(d2(z, p) for z in Z for p in P)), ' ->', 'VERIFIED' if ok else 'FAILED')
