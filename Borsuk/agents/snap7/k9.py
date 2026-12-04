#!/usr/bin/env python3
"""snap7 k9: exact 9-point set J9 in R^7 (two orthogonal unit equilateral triangles + three orthogonal radii, all on the sphere of
squared radius 1/3). Gram matrix G = diag(T, T, I/3), T = [[1/3,-1/6,-1/6],[-1/6,1/3,-1/6],[-1/6,-1/6,1/3]] (exact rationals).
Checks (exact): G is PSD of rank 7 (so J9 is realised in R^7; LDL^T pivots); |x|^2 = 1/3 for all; pairwise |x-y|^2 in {1, 2/3};
the first triangle is centred at 0 (sum = 0): smallest ball B(0, sqrt(1/3)), m(J9) = 3, diam 1. Every pair has |x-y|^2 >= 2/3, so the
far graph at T^2 = 2/3 is K9, not 8-colourable: t(J9) >= sqrt(2/3). Usage: k9.py"""
from fractions import Fraction as F
T = [[F(1, 3), F(-1, 6), F(-1, 6)], [F(-1, 6), F(1, 3), F(-1, 6)], [F(-1, 6), F(-1, 6), F(1, 3)]]
N = 9; G = [[F(0)] * N for _ in range(N)]
for b in (0, 3):
    for i in range(3):
        for j in range(3): G[b + i][b + j] = T[i][j]
for i in range(6, 9): G[i][i] = F(1, 3)
# rank / PSD by symmetric Gaussian elimination (exact)
A = [row[:] for row in G]; rank = 0; psd = True
for c in range(N):
    p = next((i for i in range(c, N) if A[i][i] != 0), None)
    if p is None:
        psd &= all(A[i][j] == 0 for i in range(c, N) for j in range(c, N)); break
    A[c], A[p] = A[p], A[c]
    for row in A: row[c], row[p] = row[p], row[c]
    piv = A[c][c]; psd &= piv > 0; rank += 1
    for i in range(c + 1, N):
        f = A[i][c] / piv
        for j in range(c, N): A[i][j] -= f * A[c][j]
d2 = {(i, j): G[i][i] + G[j][j] - 2 * G[i][j] for i in range(N) for j in range(i + 1, N)}
print('PSD:', psd, 'rank:', rank)
print('norms all 1/3:', all(G[i][i] == F(1, 3) for i in range(N)))
print('squared distances:', sorted(set(d2.values())), ' max = 1:', max(d2.values()) == 1)
print('triangle 1 centred (row sums of T are 0):', all(sum(T[i]) == 0 for i in range(3)))
print('far graph at T^2 = 2/3 complete (K9):', all(v >= F(2, 3) for v in d2.values()))
ok = psd and rank == 7 and max(d2.values()) == 1 and all(v >= F(2, 3) for v in d2.values())
print('CERTIFIED t(J9) >= sqrt(2/3) for an exact row-3 set at r = 1/3 in R^7:', ok)
