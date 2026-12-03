"""wexact.py (agent t4dep): EXACT (Fractions) evaluation of Lemmas W' and W2' on exact blocker configurations: for each F, whether
Lambda_F^2 (T^2 - 2r)^2 > 4 r |q_F|^2 (W': Omega_F empty) and > 4 (r - T^2/4) |q_F|^2 (W2': no far pair in Omega_F).  T = TN/TD.
Usage: wexact.py TN TD NAME ..."""
import sys, os, itertools
from fractions import Fraction as Fr
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import blockers
T = Fr(int(sys.argv[1]), int(sys.argv[2])); T2 = T * T
def solve(A, b):                                    # exact Gaussian elimination
    n = len(A); M = [list(map(Fr, A[i])) + [Fr(b[i])] for i in range(n)]
    for c in range(n):
        p = next(i for i in range(c, n) if M[i][c] != 0); M[c], M[p] = M[p], M[c]
        for i in range(n):
            if i != c and M[i][c] != 0:
                f = M[i][c] / M[c][c]; M[i] = [a - f * bb for a, bb in zip(M[i], M[c])]
    return [M[i][n] / M[i][i] for i in range(n)]
seen = set()
for B in blockers.load_all():
    if B['name'] not in sys.argv[3:] or B['name'] in seen: continue
    seen.add(B['name']); P = [tuple(Fr(c) for c in p) for p in B['C']]; d = len(P[0]); r = Fr(B['R'])
    if d == 5:                                        # in H = {sum = 0}: drop one coordinate (the affine relation still determines lambda)
        A = [[P[a][i] for a in range(5)] for i in range(4)] + [[1] * 5]
    else:
        A = [[P[a][i] for a in range(5)] for i in range(4)] + [[1] * 5]
    lam = solve(A, [0, 0, 0, 0, 1])
    assert all(l > 0 for l in lam) and all(sum(l * P[a][i] for a, l in enumerate(lam)) == 0 for i in range(d))
    out = {}
    for k in (2, 3, 4):
        e = w2 = 0
        for F in itertools.combinations(range(5), k):
            LF = sum(lam[b] for b in F); q = [sum(lam[b] * P[b][i] for b in F) for i in range(d)]; q2 = sum(c * c for c in q)
            lhs = LF * LF * (T2 - 2 * r) ** 2
            e += lhs > 4 * r * q2; w2 += lhs > 4 * (r - T2 / 4) * q2
        out[k] = (e, w2)
    print('%-22s r %.6f  T %s  |F|=2,3,4: W\' proves empty %s ; W2\' proves far-pair-free %s' % (B['name'], float(r), T, [out[k][0] for k in (2, 3, 4)], [out[k][1] for k in (2, 3, 4)]))
