"""kkm_verify.py — exact verifier of KKM blocking certificates (agent open5). Fractions only; explicit structural checks (no assert).
Checks (A) admissibility of K* = {p_0..p_4, x_0..x_4, y_0..y_4} in Open5's regime, (B) strict containment of x_s, y_s in the power cell s of
offsets b, (C) |x_s - y_s|^2 >= T2. Prints VERIFIED with sqrt(T2) (float) or FAILED with the first failing check.
Conclusion (Theorem KKM, KKM.md): every power diagram of the contacts (any weights chosen after seeing K*, any tie-breaking) has a part
containing two points of K* at distance >= sqrt(T2); K* has diameter <= 1, smallest ball B(0, sqrt R) with exactly the five contacts and no
3- or 4-contact representation, 3/10 <= R < 3/8.
Usage: kkm_verify.py CERT.json [...]"""
import sys, json
from fractions import Fraction as Fr

def fail(msg):
    print('FAILED:', msg); return False

def dot(u, v): return sum(a * b for a, b in zip(u, v))
def d2(u, v): return sum((a - b) ** 2 for a, b in zip(u, v))

def solve(M, rhs):
    n = len(M); A = [row[:] + [r] for row, r in zip(M, rhs)]
    for c in range(n):
        p = next((i for i in range(c, n) if A[i][c] != 0), None)
        if p is None: return None
        A[c], A[p] = A[p], A[c]
        for i in range(n):
            if i != c and A[i][c] != 0:
                f = A[i][c] / A[c][c]; A[i] = [a - f * bb for a, bb in zip(A[i], A[c])]
    return [A[i][n] / A[i][i] for i in range(n)]

def verify(path):
    D = json.load(open(path))
    R = Fr(D['R']); P = [[Fr(t) for t in p] for p in D['contacts']]
    X = [[Fr(t) for t in p] for p in D['x']]; Y = [[Fr(t) for t in p] for p in D['y']]
    b = [Fr(t) for t in D['b']]; T2 = Fr(D['T2'])
    if not (len(P) == 5 and len(X) == 5 and len(Y) == 5 and len(b) == 5 and all(len(v) == 4 for v in P + X + Y)):
        return fail('shape')
    if not (Fr(3, 10) <= R < Fr(3, 8)): return fail('R range')
    if any(dot(p, p) != R for p in P): return fail('contact on sphere')
    lam = solve([[P[a][i] for a in range(5)] for i in range(4)] + [[Fr(1)] * 5], [Fr(0)] * 4 + [Fr(1)])
    if lam is None or any(l <= 0 for l in lam): return fail('lambda > 0 (centre interior to the contact simplex)')
    if any(d2(P[a], P[c]) > 1 for a in range(5) for c in range(a + 1, 5)): return fail('contact distances')
    Z = X + Y
    if any(dot(z, z) >= R for z in Z): return fail('points strictly inside the ball')
    if any(d2(z, p) > 1 for z in Z for p in P): return fail('points within 1 of the contacts')
    if any(d2(Z[i], Z[j]) > 1 for i in range(10) for j in range(i + 1, 10)): return fail('pairwise distances <= 1')
    for s in range(5):
        for z in (X[s], Y[s]):
            for t in range(5):
                if t != s and not (dot(z, [P[s][i] - P[t][i] for i in range(4)]) + b[s] - b[t] > 0):
                    return fail('strict cell containment s=%d t=%d' % (s, t))
    if any(d2(X[s], Y[s]) < T2 for s in range(5)): return fail('pair distances >= T')
    if not (Fr(0) < T2 <= 1): return fail('T2 range')
    print('VERIFIED', path, 'R = %.7f' % float(R), 'T = %.6f' % (float(T2) ** 0.5), 'lam_min = %.4f' % float(min(lam)))
    return True

if __name__ == '__main__':
    ok = all([verify(f) for f in sys.argv[1:]])
    print('ALL VERIFIED' if ok else 'SOME FAILED')
    sys.exit(0 if ok else 1)
