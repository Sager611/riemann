"""drq_exact.py — EXACT R5-membership check (DRq part, r > 77/208) of a certificate configuration (agent open5b), mirroring low5's
frontier.in_DRp (T4h' covers: Lemma R' lam_min <= lam*(r); Lemma P instances (a)-(d) via eta_m = lam_m dist(p_m, conv T_m); the direct
T4h' cover of DR_note Result 2) and the two SNAP strips, all with rational arithmetic (squared distances, no square roots).
Usage: drq_exact.py CERT.json [...]"""
import sys, json
from fractions import Fraction as Fr
from itertools import combinations
def dot(u, v): return sum(a * b for a, b in zip(u, v))
def sub(u, v): return [a - b for a, b in zip(u, v)]
def solve(M, v):
    n = len(M); A = [row[:] + [v[i]] for i, row in enumerate(M)]
    for c in range(n):
        p = next((i for i in range(c, n) if A[i][c] != 0), None)
        if p is None: return None
        A[c], A[p] = A[p], A[c]
        for i in range(n):
            if i != c and A[i][c] != 0:
                f = A[i][c] / A[c][c]; A[i] = [x - f * y for x, y in zip(A[i], A[c])]
    return [A[i][n] / A[i][i] for i in range(n)]
def proj_aff(x, F):
    """exact projection of x onto aff F: returns (barycentric coords, squared distance)"""
    if len(F) == 1: return [Fr(1)], dot(sub(x, F[0]), sub(x, F[0]))
    E = [sub(f, F[0]) for f in F[1:]]
    G = [[dot(a, b) for b in E] for a in E]; rhs = [dot(a, sub(x, F[0])) for a in E]
    c = solve(G, rhs)
    y = [F[0][i] + sum(c[j] * E[j][i] for j in range(len(E))) for i in range(len(x))]
    return [1 - sum(c)] + c, dot(sub(x, y), sub(x, y))
def dist2_conv(x, T):
    best = None
    for k in range(1, len(T) + 1):
        for F in combinations(T, k):
            mu, d2 = proj_aff(x, list(F))
            if all(m >= 0 for m in mu) and (best is None or d2 < best): best = d2
    return best
def sqrt_le(a2, c, k, r):
    """is a <= min(c, sqrt(max(r - k, 0)))  given a2 = a^2, a >= 0 (exact)"""
    return a2 <= c * c and a2 <= max(r - k, Fr(0))
RB = Fr(3256431, 8695552)
for f in sys.argv[1:]:
    D = json.load(open(f), parse_float=Fr, parse_int=Fr); R = Fr(D['R']); P = [[Fr(t) for t in p] for p in D['contacts5']]
    lam = solve([[P[t][i] for t in range(5)] for i in range(4)] + [[Fr(1)] * 5], [Fr(0)] * 4 + [Fr(1)])
    hd2 = []                                   # dist(0, aff T_m)^2
    for m in range(5):
        T = [P[a] for a in range(5) if a != m]; hd2.append(proj_aff([Fr(0)] * 5, T)[1])
    d2 = min(hd2)
    snap = (R - d2 >= Fr(369, 1000) and d2 < Fr(54, 10000) ** 2) or (R - d2 >= Fr(37, 100) and d2 < Fr(139, 10000) ** 2)
    out = {'R': float(R), 'd': float(d2) ** 0.5, 'SNAP strip': snap}
    if not (Fr(77, 208) < R < RB):
        out['note'] = 'R not in (77/208, r_B): DRq checks not applicable'; print(f, out); continue
    a = Fr(77, 208)
    r_prime = any(lam[m] <= Fr(2, 27) and R * (1 - 2 * lam[m]) / (1 - lam[m]) ** 2 >= a for m in range(5))
    eta2 = [lam[m] ** 2 * dist2_conv(P[m], [P[x] for x in range(5) if x != m]) for m in range(5)]
    insts = [(Fr(41, 1024), Fr(50463, 136316)), (Fr(1, 16), Fr(50351, 135868)), (Fr(3, 64), Fr(25251, 68236)), (Fr(9, 128), Fr(25105, 67652))]
    lemP = any(sqrt_le(eta2[m], c, k, R) for m in range(5) for c, k in insts)
    S = [[1 - dot(sub(P[i], P[j]), sub(P[i], P[j])) for j in range(5)] for i in range(5)]
    direct = False
    for m in range(5):
        T = [x for x in range(5) if x != m]; sT = sum(S[x][y] for i, x in enumerate(T) for y in T[i + 1:]); dist2 = hd2[m]
        for (Dd, Hm, Hp) in ((Fr(529, 8192), Fr(9, 128), Fr(3, 32)), (Fr(1199, 16384), Fr(1, 16), Fr(17, 256)), (Fr(675, 8192), Fr(3, 64), Fr(9, 128)), (Fr(1311, 16384), Fr(41, 1024), Fr(1, 16))):
            far = dist2 * 4 * (1 - lam[m]) ** 2 > lam[m] ** 2          # dist > lam/(2(1 - lam))
            if sT <= Dd and dist2 <= Hp * Hp and (dist2 <= Hm * Hm or far): direct = True
    inR5 = not (snap or r_prime or lemP or direct)
    out.update({'lam_min': float(min(lam)), 'eta_min': float(min(eta2)) ** 0.5, "Lemma R'": r_prime, 'Lemma P (a)-(d)': lemP, 'direct cover': direct, 'IN R5 (DRq)': inR5})
    print(f, out)

