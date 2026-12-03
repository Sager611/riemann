"""kkm_verify2.py — second, independent exact verifier for KKM blocking certificates (agent open5).
Integer arithmetic only: every rational is put over one common denominator Dn (lcm of all denominators), so a point is an integer vector
over Dn; squared distances become integers over Dn^2 and are compared with integers. Determinant-based barycentric check (Cramer, integers).
Checks the same claims as kkm_verify.py (admissibility, strict cell containment, far pairs >= T2) but shares no code with it.
Usage: kkm_verify2.py CERT.json [...]"""
import sys, json
from fractions import Fraction
from math import lcm

def ints(D):
    vals = [Fraction(D['R']), Fraction(D['T2'])] + [Fraction(t) for row in D['contacts'] + D['x'] + D['y'] for t in row] + [Fraction(t) for t in D['b']]
    Dn = 1
    for v in vals: Dn = lcm(Dn, v.denominator)
    I = lambda v: (Fraction(v) * Dn).numerator
    return Dn, I

def det(M):
    # Bareiss fraction-free determinant on an integer matrix
    M = [row[:] for row in M]; n = len(M); sign = 1; prev = 1
    for k in range(n - 1):
        if M[k][k] == 0:
            sw = next((i for i in range(k + 1, n) if M[i][k] != 0), None)
            if sw is None: return 0
            M[k], M[sw] = M[sw], M[k]; sign = -sign
        for i in range(k + 1, n):
            for j in range(k + 1, n):
                M[i][j] = (M[i][j] * M[k][k] - M[i][k] * M[k][j]) // prev
        prev = M[k][k]
    return sign * M[n - 1][n - 1]

def check(path):
    D = json.load(open(path)); Dn, I = ints(D)
    P = [[I(t) for t in p] for p in D['contacts']]; X = [[I(t) for t in p] for p in D['x']]; Y = [[I(t) for t in p] for p in D['y']]
    B = [I(t) for t in D['b']]; R = I(D['R']); T2 = I(D['T2'])          # R, T2 scaled by Dn (not Dn^2): compare carefully below
    if not (len(P) == len(X) == len(Y) == len(B) == 5 and all(len(v) == 4 for v in P + X + Y)): return 'shape'
    sq = lambda u: sum(a * a for a in u); d2 = lambda u, v: sum((a - b) ** 2 for a, b in zip(u, v)); dot = lambda u, v: sum(a * b for a, b in zip(u, v))
    # squared norms of scaled vectors are Dn^2 * true; R true = R/Dn -> Dn^2 * R_true = Dn * R
    if not (10 * R >= 3 * Dn and 8 * R < 3 * Dn): return 'R range'
    if any(sq(p) != Dn * R for p in P): return 'contacts on sphere'
    if any(d2(P[a], P[c]) > Dn * Dn for a in range(5) for c in range(a + 1, 5)): return 'contact distances'
    # 0 in the interior of conv(P): barycentric coordinates by Cramer on [P^T; 1], all of the same sign as the determinant
    M = [[P[a][i] for a in range(5)] for i in range(4)] + [[Dn] * 5]
    d0 = det(M)
    if d0 == 0: return 'affinely dependent'
    for a in range(5):
        Ma = [row[:] for row in M]
        for i in range(5): Ma[i][a] = 0 if i < 4 else Dn
        if det(Ma) * d0 <= 0: return 'lambda_%d not positive' % a
    Z = X + Y
    if any(sq(z) >= Dn * R for z in Z): return 'strictly inside ball'
    if any(d2(z, p) > Dn * Dn for z in Z for p in P): return 'within 1 of contacts'
    if any(d2(Z[i], Z[j]) > Dn * Dn for i in range(10) for j in range(i + 1, 10)): return 'diameter <= 1'
    # cell: <z, p_s - p_t> + b_s - b_t > 0 ; scaled: <Z, P_s - P_t> (Dn^2 * true) + Dn * (B_s - B_t) (Dn^2 * true)
    for s in range(5):
        for z in (X[s], Y[s]):
            for t in range(5):
                if t != s and not (dot(z, [P[s][k] - P[t][k] for k in range(4)]) + Dn * (B[s] - B[t]) > 0): return 'cell %d/%d' % (s, t)
    if any(d2(X[s], Y[s]) < Dn * T2 for s in range(5)): return 'far pairs'
    if not (0 < T2 <= Dn): return 'T2 range'
    return None

ok = True
for f in sys.argv[1:]:
    e = check(f); ok &= e is None
    print(('VERIFIED2 ' if e is None else 'FAILED2 (' + e + ') ') + f)
print('ALL VERIFIED2' if ok else 'SOME FAILED2'); sys.exit(0 if ok else 1)
