"""ratconf.py — exact rational five-contact configuration from a float one (agent open5; low5's construction: R = k/DEN^2, a four-squares
rational point N on |p|^2 = R, each contact = second intersection of the line N -> target with the sphere). Output in low5's cert format
{R, contacts} (fraction strings); checks lambda > 0 and pairwise distances <= 1 exactly.  Usage: ratconf.py IN.json OUT.json [DENEXP]"""
import sys, json, math
from fractions import Fraction as Fr
J = json.load(open(sys.argv[1])); P = J['P']; r0 = float(J['r']); DEN = 2 ** (int(sys.argv[3]) if len(sys.argv) > 3 else 12)
def four_squares(k):
    for a in range(math.isqrt(k), -1, -1):
        for b in range(min(a, math.isqrt(k - a * a)), -1, -1):
            for c in range(min(b, math.isqrt(k - a * a - b * b)), -1, -1):
                d2 = k - a * a - b * b - c * c; d = math.isqrt(d2)
                if d * d == d2 and d <= c: return [a, b, c, d]
k = int(round(r0 * DEN * DEN)); R = Fr(k, DEN * DEN); N = [Fr(t, DEN) for t in four_squares(k)]; sc = math.sqrt(float(R) / r0)
def onsphere(target):
    t = [Fr(round(v * sc * 10 ** 12), 10 ** 12) for v in target]
    d = [t[i] - N[i] for i in range(4)]; dd = sum(x * x for x in d)
    s = -2 * sum(N[i] * d[i] for i in range(4)) / dd          # N + s d on the sphere (s != 0)
    return [N[i] + s * d[i] for i in range(4)]
C = [onsphere(p) for p in P]
assert all(sum(x * x for x in p) == R for p in C)
def solve(M, rhs):
    n = len(M); A = [row[:] + [v] for row, v in zip(M, rhs)]
    for c in range(n):
        p = next(i for i in range(c, n) if A[i][c] != 0); A[c], A[p] = A[p], A[c]
        for i in range(n):
            if i != c and A[i][c] != 0:
                f = A[i][c] / A[c][c]; A[i] = [a - f * b for a, b in zip(A[i], A[c])]
    return [A[i][n] / A[i][i] for i in range(n)]
lam = solve([[C[a][i] for a in range(5)] for i in range(4)] + [[Fr(1)] * 5], [Fr(0)] * 4 + [Fr(1)])
d2 = max(sum((C[a][i] - C[b][i]) ** 2 for i in range(4)) for a in range(5) for b in range(a + 1, 5))
ok = all(l > 0 for l in lam) and d2 <= 1
json.dump({'R': str(R), 'contacts': [[str(x) for x in p] for p in C], 'src': sys.argv[1]}, open(sys.argv[2], 'w'))
print(sys.argv[2], 'R =', float(R), 'lam =', [round(float(l), 4) for l in lam], 'max contact dist^2 =', float(d2), 'OK' if ok else 'FAILED')
