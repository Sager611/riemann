"""Exact checks for REDUCTION.md (rational arithmetic; dot product on W is x x' + 3 y y', p0=(1,0), p1=(-1/2,1/2), p2=(-1/2,-1/2))."""
from fractions import Fraction as Q
import random, sys
def need(c, m):
    if not c: print('FAILED', m); sys.exit(1)
P = [(Q(1), Q(0)), (Q(-1, 2), Q(1, 2)), (Q(-1, 2), Q(-1, 2))]
w = lambda u, v: u[0]*v[0] + 3*u[1]*v[1]
e = lambda b, c: b[0]*c[0] + b[1]*c[1]
need(all(w(P[i], P[j]) == (1 if i == j else Q(-1, 2)) for i in range(3) for j in range(3)), 'contacts')
def coords(u, b):
    d = 1 - w(u, u) - e(b, b); return d, [(1 + d)/3 + Q(2, 3)*w(u, p) for p in P]
def identity(rng, coef=3):
    r = lambda: Q(rng.randint(-40, 40), rng.randint(1, 40)); u, v, b, c = [(r(), r()) for _ in range(4)]
    (d, a), (d2, a2) = coords(u, b), coords(v, c)
    dist = w(u, u) + w(v, v) - 2*w(u, v) + e(b, b) + e(c, c) - 2*e(b, c)
    ok = 3 - dist == coef*sum(x*y for x, y in zip(a, a2)) + 2*e(b, c) - d*d2
    return ok and sum(a) == 1 + d and e(b, b) == Q(3, 2) + d*d/2 - Q(3, 2)*sum(x*x for x in a) and all((3 - (w(u, u) + 1 - 2*w(u, p) + e(b, b)) == 3*x) for p, x in zip(P, a))
rng = random.Random(1)
# (N) is polynomial of degree <= 4 in each of 8 variables; random rational points are a check, the proof is the displayed computation
need(all(identity(rng) for _ in range(4000)), 'identity'); need(not all(identity(rng, 2) for _ in range(20)), 'mutated identity must fail')
# lemma, step 3: a.a' >= d d' on the exact constraint set (rational grid), and the mutated constant 7/2 must fail somewhere
def grid(n):
    out = []
    for D in range(0, 7):
        d = Q(D, 12)
        for i in range(n + 1):
            for j in range(n + 1 - i):
                a = [(1 + d)*Q(k, n) for k in (i, j, n - i - j)]
                if sum(x*x for x in a) <= 1 + d*d/3: out.append((d, a))
    return out
G = grid(24); worst = min((sum(x*y for x, y in zip(a, c)) - d*f) for d, a in G for f, c in G if d + f <= Q(1, 2)); need(worst >= 0, 'step 3')
bad = any(sum(x*y for x, y in zip(a, c)) < Q(7, 2)*d*f for d, a in G for f, c in G if d + f <= Q(1, 2))
need(bad, 'mutated constant must fail')
print('identity (N): 4000 rational instances ok; coefficient 2 rejected'); print('a.a\' >= dd\': grid of %d states ok, minimum %s; constant 7/2 rejected: %s' % (len(G), worst, bad))
