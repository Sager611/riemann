"""kkm_verify_gen2.py — second, independent exact verifier (integer arithmetic over one common denominator) for aligned-fan KKM blocking
certificates at general five-contact configurations (agent open5b). Shares no code with kkm_verify_gen.py.
Conditions (all integers after scaling by the common denominator L):
 H:  every vector has coordinate sum 0.
 AL: M = sum_t p_t (e_t - 1/5)^T, M_ij = p_j[i] - S_i/5 (S = sum_t p_t): symmetric  <=>  5 (p_j[i] - p_i[j]) = S_i - S_j; positive definite on H:
     Bareiss leading principal minors of G_jk = g_j^T M g_k > 0, basis g_k = e_k - e_{k+1} (k = 0..3).
 A:  |p_t|^2 = R (all t); 3/10 <= R < 3/8; lambda by Cramer with Bareiss determinants: det(A_t) det(A) > 0 for all t; contacts pairwise <= 1;
     ten points: |z|^2 < R, |z - p_t|^2 <= 1, pairwise <= 1.
 B:  cell s (frame e_t - 1/5): z_s - z_t + b_s - b_t > 0 for t != s.
 C:  T2 == 1 and |x_s - y_s|^2 >= T2; explicit shape check (5 contacts, 5 + 5 points of length 5, 5 offsets).
Usage: kkm_verify_gen2.py CERT.json [...]"""
import sys, json
from fractions import Fraction as Fr
from math import lcm
def bareiss_det(M):
    A = [r[:] for r in M]; n = len(A); sign = 1; prev = 1
    for k in range(n - 1):
        if A[k][k] == 0:
            sw = next((i for i in range(k + 1, n) if A[i][k] != 0), None)
            if sw is None: return 0
            A[k], A[sw] = A[sw], A[k]; sign = -sign
        for i in range(k + 1, n):
            for j in range(k + 1, n):
                A[i][j] = (A[i][j] * A[k][k] - A[i][k] * A[k][j]) // prev
        prev = A[k][k]
    return sign * A[n - 1][n - 1]
def run(path):
    D = json.load(open(path), parse_float=Fr, parse_int=Fr)
    if not (len(D['contacts5']) == len(D['x']) == len(D['y']) == len(D['b']) == 5 and all(len(v) == 5 for v in D['contacts5'] + D['x'] + D['y'])): return 'shape'
    if Fr(D['T2']) != 1: return 'T2 must equal 1'
    vals = [Fr(D['R']), Fr(D['T2'])] + [Fr(t) for p in D['contacts5'] + D['x'] + D['y'] for t in p] + [Fr(t) for t in D['b']]
    L = 1
    for v in vals: L = lcm(L, v.denominator)
    I = lambda v: int(Fr(v) * L)
    P = [[I(t) for t in p] for p in D['contacts5']]; X = [[I(t) for t in p] for p in D['x']]; Y = [[I(t) for t in p] for p in D['y']]
    B = [I(t) for t in D['b']]; RL2 = Fr(D['R']) * L * L; T2L2 = Fr(D['T2']) * L * L; L2 = L * L
    nn = lambda u: sum(a * a for a in u); dd = lambda u, v: sum((a - b) ** 2 for a, b in zip(u, v))
    if any(sum(v) != 0 for v in P + X + Y): return 'H'
    S = [sum(P[t][i] for t in range(5)) for i in range(5)]
    if any(5 * (P[j][i] - P[i][j]) != S[i] - S[j] for i in range(5) for j in range(5)): return 'AL symmetric'
    # 5 L M_ij = 5 P_j[i] - S_i  (integers)
    M5 = [[5 * P[j][i] - S[i] for j in range(5)] for i in range(5)]
    g = [[(1 if i == k else 0) - (1 if i == k + 1 else 0) for i in range(5)] for k in range(4)]
    G = [[sum(g[j][i] * M5[i][l] * g[k][l] for i in range(5) for l in range(5)) for k in range(4)] for j in range(4)]
    if not all(bareiss_det([r[:m] for r in G[:m]]) > 0 for m in range(1, 5)): return 'AL positive definite'
    if not (Fr(3, 10) <= Fr(D['R']) < Fr(3, 8)): return 'R range'
    if any(nn(p) != RL2 for p in P): return 'sphere'
    A = [[P[t][i] for t in range(5)] for i in range(4)] + [[1] * 5]; dA = bareiss_det(A)
    if dA == 0: return 'affine dependence'
    for t in range(5):
        At = [[(0 if i < 4 else 1) if c == t else A[i][c] for c in range(5)] for i in range(5)]
        if bareiss_det(At) * dA <= 0: return 'lambda_%d <= 0' % t
    if any(dd(P[i], P[j]) > L2 for i in range(5) for j in range(i + 1, 5)): return 'contacts > 1'
    Z = X + Y
    if any(nn(z) >= RL2 for z in Z): return 'ball'
    if any(dd(z, p) > L2 for z in Z for p in P): return 'contact distance'
    if any(dd(Z[i], Z[j]) > L2 for i in range(10) for j in range(i + 1, 10)): return 'pairwise'
    for s in range(5):
        for z in (X[s], Y[s]):
            if any(z[s] - z[t] + B[s] - B[t] <= 0 for t in range(5) if t != s): return 'cell %d' % s
    if any(dd(X[s], Y[s]) < T2L2 for s in range(5)): return 'far pairs'
    if not (0 < Fr(D['T2']) <= 1): return 'T2'
    return None
ok = True
for f in sys.argv[1:]:
    e = run(f); ok &= e is None
    print(('VERIFIED2 ' if e is None else 'FAILED2 (%s) ' % e) + f)
print('ALL VERIFIED2' if ok else 'SOME FAILED2'); sys.exit(0 if ok else 1)

