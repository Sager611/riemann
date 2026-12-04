#!/usr/bin/env python3
"""jung8 K8-straddling, pool P2L: V (regular 7-simplex) + two-level boundary points of both completions
Delta+ = V u {a+}, Delta- = V u {a-}.  Coordinates: mu in Q(sqrt6)^8 (barycentric w.r.t. V, sum 1), height s.
|x-y|^2 = |mu-mu'|^2/2 + (s-s')^2 (V realised as e_j/sqrt2 in R^8 x height).  a+ = (1/8 * 1, 3/4).
Two-level point of Delta+: lambda in R^9 (index 8 = apex) = a on a k-set S, b elsewhere, k a + (9-k) b = 1,
k a^2 + (9-k) b^2 = 1 + 2b (on the spheres of the low vertices).  (mu_j = lambda_j + lambda_8/8, s = 3/4 lambda_8.)
Solutions: k=2 (2/3, -1/21), k=5 (1/3, -1/6), k=8 (1/6, -1/3) rational; k=4, 6 in Q(sqrt6); k=3, 7 need sqrt21 (omitted).
Mirror s -> -s gives Delta-.  Writes pool.json: points (exact strings), classes, unit/far pairs."""
import json, itertools, sys
from fractions import Fraction as F
sys.path.insert(0, __file__.rsplit('/', 1)[0])
from q6 import add, sub, mul, scal, sign, rat, to_float
# two-level solutions (a, b) as Q(sqrt6) elements, derived by hand (checked below)
SOL = {2: (rat(F(2, 3)), rat(F(-1, 21))), 5: (rat(F(1, 3)), rat(F(-1, 6))), 8: (rat(F(1, 6)), rat(F(-1, 3)))}
# k=4: 4a+5b=1, 4a^2+5b^2=1+2b -> 45 b^2 - 18 b - 3 = 0 (times 4): b = (6 - sqrt(36+... )) ; solve generally:
def solve(k):
    # b from: k a + (9-k) b = 1, a = (1-(9-k)b)/k ; k a^2 + (9-k) b^2 - 2b - 1 = 0
    # => (1-(9-k)b)^2/k + (9-k) b^2 - 2b - 1 = 0  => multiply k: (9-k)^2 b^2 - 2(9-k) b + 1 + k(9-k) b^2 - 2k b - k = 0
    A = F((9 - k) ** 2 + k * (9 - k)); B = F(-2 * (9 - k) - 2 * k); C = F(1 - k)
    disc = B * B - 4 * A * C          # = 4*9^2 ... check it is 6 * square
    return A, B, C, disc
for k in (4, 6):
    A, B, C, disc = solve(k)
    # disc = 6 * t^2 with t rational?
    t2 = disc / 6; num, den = t2.numerator, t2.denominator
    import math
    tn, td = math.isqrt(num), math.isqrt(den)
    assert tn * tn == num and td * td == den, (k, disc)
    t = F(tn, td)
    b = (F(-B) / (2 * A), -t / (2 * A))           # smaller root: (-B - sqrt(disc)) / (2A)
    a = scal(F(1, k), sub(rat(1), scal(F(9 - k), b)))
    SOL[k] = (a, b)
def check(k, a, b):
    s1 = add(scal(F(k), a), scal(F(9 - k), b))
    s2 = sub(add(scal(F(k), mul(a, a)), scal(F(9 - k), mul(b, b))), add(rat(1), scal(F(2), b)))
    assert s1 == rat(1) and s2 == rat(0), (k, s1, s2)
    assert sign(sub(a, b)) > 0
for k, (a, b) in SOL.items(): check(k, a, b)
pts, cls = [], []
for j in range(8):          # V
    pts.append(([rat(1) if i == j else rat(0) for i in range(8)], rat(0))); cls.append('V%d' % j)
for k, (a, b) in sorted(SOL.items()):
    for S in itertools.combinations(range(9), k):
        lam = [a if i in S else b for i in range(9)]
        mu = [add(lam[i], scal(F(1, 8), lam[8])) for i in range(8)]
        s = scal(F(3, 4), lam[8])
        tag = 'k%d_%s' % (k, ''.join(map(str, S)))
        pts.append((mu, s)); cls.append('P' + tag)                          # Delta+ point
        pts.append((mu, scal(F(-1), s))); cls.append('M' + tag)             # mirror (Delta- point)
# dedupe (points with s = 0 coincide with their mirror)
seen = {}; P, C = [], []
for (mu, s), c in zip(pts, cls):
    key = (tuple(mu), s)
    if key in seen: continue
    seen[key] = len(P); P.append((mu, s)); C.append(c)
n = len(P)
def d2(i, j):
    (m1, s1), (m2, s2) = P[i], P[j]
    acc = rat(0)
    for u, v in zip(m1, m2):
        d = sub(u, v); acc = add(acc, mul(d, d))
    ds = sub(s1, s2)
    return add(scal(F(1, 2), acc), mul(ds, ds))
unit, far = [], []
for i in range(n):
    for j in range(i + 1, n):
        sg = sign(sub(d2(i, j), rat(1)))
        if sg == 0: unit.append((i, j))
        elif sg > 0: far.append((i, j))
def es(x): return [str(x[0]), str(x[1])]
out = {'n': n, 'classes': C, 'points': [[[es(u) for u in mu], es(s)] for mu, s in P],
       'unit': unit, 'far': far, 'note': 'coordinates (p,q) = p + q sqrt6; V = indices 0..7'}
json.dump(out, open(__file__.rsplit('/', 1)[0] + '/pool.json', 'w'))
print(json.dumps({'n': n, 'unit': len(unit), 'far': len(far), 'ks': sorted(SOL), 'a_b_float': {k: [to_float(a), to_float(b)] for k, (a, b) in SOL.items()}}))
