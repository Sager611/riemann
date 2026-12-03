"""verify_sym2.py — second exact verifier (integers over a common denominator) for the S3 x S2 EQ+ certificates (agent open5b).
Independent route for the frame: instead of comparing with an explicit list it checks that the frame is REGULAR (Gram) and INVARIANT as a set
under the three generators (then Lemma EQ+ says it is one of the four equivariant frames up to scale), and that the four certificates of a
configuration carry four pairwise different frames (as sets). Contacts: symmetric under the generators. Admissibility, cells, unit pairs as in
kkm_verify_gen2.py. Usage: verify_sym2.py CERT.json [...]"""
import sys, json
from fractions import Fraction as Fr
from math import lcm, gcd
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
GENS = [(2, 1, 0, 3, 4), (2, 1, 4, 3, 0), (0, 3, 2, 1, 4)]     # g[i] = image of index i
def act(g, x):
    y = [0] * 5
    for i in range(5): y[g[i]] = x[i]
    return y
def run(D):
    if not (len(D['contacts5']) == len(D['frame5']) == len(D['x']) == len(D['y']) == len(D['b']) == 5 and all(len(v) == 5 for v in D['contacts5'] + D['frame5'] + D['x'] + D['y'])): return 'shape', None
    if Fr(D['T2']) != 1: return 'T2 must equal 1', None
    vals = [Fr(D['R']), Fr(D['T2'])] + [Fr(t) for p in D['contacts5'] + D['x'] + D['y'] for t in p] + [Fr(t) for t in D['b']]
    L = 1
    for v in vals: L = lcm(L, v.denominator)
    I = lambda v: int(Fr(v) * L)
    P = [[I(t) for t in p] for p in D['contacts5']]; X = [[I(t) for t in p] for p in D['x']]; Y = [[I(t) for t in p] for p in D['y']]
    B = [I(t) for t in D['b']]; F = [[int(Fr(t)) for t in p] for p in D['frame5']]
    if any(Fr(t).denominator != 1 for p in D['frame5'] for t in p): return 'frame not integral', None
    RL2 = Fr(D['R']) * L * L; T2L2 = Fr(D['T2']) * L * L; L2 = L * L
    nn = lambda u: sum(a * a for a in u); dd = lambda u, v: sum((a - b) ** 2 for a, b in zip(u, v)); dt = lambda u, v: sum(a * b for a, b in zip(u, v))
    if any(sum(v) != 0 for v in P + X + Y + F): return 'H', None
    n0 = nn(F[0])
    if n0 == 0 or any(4 * dt(F[i], F[j]) != (4 * n0 if i == j else -n0) for i in range(5) for j in range(5)): return 'frame not regular', None
    Fset = sorted(map(tuple, F))
    for g in GENS:
        if any(act(g, P[t]) != P[g[t]] for t in range(5)): return 'contacts not symmetric', None
        if sorted(tuple(act(g, f)) for f in F) != Fset: return 'frame not invariant', None
    if not (Fr(3, 10) <= Fr(D['R']) < Fr(3, 8)): return 'R range', None
    if any(nn(p) != RL2 for p in P): return 'sphere', None
    A = [[P[t][i] for t in range(5)] for i in range(4)] + [[1] * 5]; dA = bareiss_det(A)
    if dA == 0: return 'affine dependence', None
    for t in range(5):
        At = [[(0 if i < 4 else 1) if c == t else A[i][c] for c in range(5)] for i in range(5)]
        if bareiss_det(At) * dA <= 0: return 'lambda', None
    if any(dd(P[i], P[j]) > L2 for i in range(5) for j in range(i + 1, 5)): return 'contacts > 1', None
    Z = X + Y
    if any(nn(z) >= RL2 for z in Z): return 'ball', None
    if any(dd(z, p) > L2 for z in Z for p in P): return 'contact distance', None
    if any(dd(Z[i], Z[j]) > L2 for i in range(10) for j in range(i + 1, 10)): return 'pairwise', None
    for s in range(5):
        for z in (X[s], Y[s]):
            if any(dt(z, [F[s][k] - F[t][k] for k in range(5)]) + B[s] - B[t] <= 0 for t in range(5) if t != s): return 'cell %d' % s, None
    if any(dd(X[s], Y[s]) < T2L2 for s in range(5)): return 'far pairs', None
    if not (0 < Fr(D['T2']) <= 1): return 'T2', None
    g0 = 0
    for f in F:
        for t in f: g0 = gcd(g0, abs(t))
    prim = tuple(sorted(tuple(t // g0 for t in f) for f in F))     # the frame as a set of directions modulo a common positive factor
    return None, prim
ok = True; groups = {}
for f in [x for x in sys.argv[1:] if not x.startswith('--')]:
    D = json.load(open(f), parse_float=Fr, parse_int=Fr); e, fs = run(D); ok &= e is None
    print(('VERIFIED2 ' if e is None else 'FAILED2 (%s) ' % e) + f)
    if e is None:
        groups.setdefault(json.dumps([[str(t) for t in p] for p in D['contacts5']]), set()).add(fs)
ALLOW = '--allow-incomplete' in sys.argv
for k, fsets in groups.items():
    full = len(fsets) == 4; ok &= full or ALLOW
    print('CONFIG: %d pairwise different invariant regular frames (modulo a common positive factor) blocked%s' % (len(fsets), ' -> ALL FOUR' if full else ' -> INCOMPLETE'))
print('ALL VERIFIED2' if ok else 'SOME FAILED2'); sys.exit(0 if ok else 1)

