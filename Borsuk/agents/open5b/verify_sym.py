"""verify_sym.py — exact verifier (Fractions) for KKM blocking certificates of the four S3 x S2-equivariant regular frames at an
S3 x S2-symmetric five-contact configuration (agent open5b). Explicit checks, no assert.
 (G) contacts symmetric: for g in {(0 2), (0 2 4), (1 3)} (acting on coordinates and labels) g.p_t = p_{g(t)};
 (F) frame5 is exactly one of the four lists f_k = 2 (sa e + 5 sb w_k) (k = 0,2,4), f_1 = 3 (-sa e + 5 s), f_3 = 3 (-sa e - 5 s),
     e = (2,-3,2,-3,2), w_k = 3 e_k - (e_0 + e_2 + e_4), s = e_1 - e_3; Gram regular (|f|^2 = 720, <f_i, f_j> = -180);
 (A) |p_t|^2 = R, LO <= R < HI; lambda > 0 (exact solve); contacts pairwise <= 1; ten points strictly in the ball, within 1 of every contact,
     pairwise <= 1;  (B) x_s, y_s strictly inside cell s: <z, f_s - f_t> + b_s - b_t > 0;  (C) T2 == 1 and |x_s - y_s|^2 >= T2.
 SET: certificates with identical contacts must cover all four labels (++, +-, -+, --); otherwise exit status 1 (unless --allow-incomplete).
Usage: verify_sym.py [--lo=..] [--hi=..] CERT.json [...]"""
import sys, json
from fractions import Fraction as Fr
def dot(u, v): return sum(a * b for a, b in zip(u, v))
def d2(u, v): return sum((a - b) ** 2 for a, b in zip(u, v))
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
LO, HI = Fr(3, 10), Fr(3, 8)
E = [2, -3, 2, -3, 2]; S = [0, 1, 0, -1, 0]
def W(k): return [3 * (i == k) - int(i in (0, 2, 4)) for i in range(5)]
def frame(sa, sb):
    F = [None] * 5
    for k in (0, 2, 4): F[k] = [Fr(2 * (sa * E[i] + 5 * sb * W(k)[i])) for i in range(5)]
    F[1] = [Fr(3 * (-sa * E[i] + 5 * S[i])) for i in range(5)]; F[3] = [Fr(3 * (-sa * E[i] - 5 * S[i])) for i in range(5)]
    return F
FRAMES = {'%+d%+d' % (sa, sb): frame(sa, sb) for sa in (1, -1) for sb in (1, -1)}
GENS = [{0: 2, 2: 0, 1: 1, 3: 3, 4: 4}, {0: 2, 2: 4, 4: 0, 1: 1, 3: 3}, {1: 3, 3: 1, 0: 0, 2: 2, 4: 4}]
def act(g, x):   # (g.x)_{g(i)} = x_i
    y = [None] * 5
    for i in range(5): y[g[i]] = x[i]
    return y
def check(D):
    R = Fr(D['R']); P = [[Fr(t) for t in p] for p in D['contacts5']]; V = [[Fr(t) for t in p] for p in D['frame5']]
    X = [[Fr(t) for t in p] for p in D['x']]; Y = [[Fr(t) for t in p] for p in D['y']]; b = [Fr(t) for t in D['b']]; T2 = Fr(D['T2'])
    if not (len(P) == len(V) == len(X) == len(Y) == len(b) == 5 and all(len(v) == 5 for v in P + V + X + Y)): return 'shape'
    if any(sum(v) != 0 for v in P + X + Y): return 'hyperplane'
    for g in GENS:
        if any(act(g, P[t]) != P[g[t]] for t in range(5)): return 'contacts not S3xS2-symmetric'
    lab = next((k for k, F in FRAMES.items() if F == V), None)
    if lab is None or lab != D.get('frame_label'): return 'frame not one of the four equivariant frames (or label mismatch)'
    if not all(dot(V[i], V[j]) == (720 if i == j else -180) for i in range(5) for j in range(5)): return 'frame Gram'
    if not (LO <= R < HI): return 'R range'
    if any(dot(p, p) != R for p in P): return 'sphere'
    lam = solve([[P[t][i] for t in range(5)] for i in range(4)] + [[Fr(1)] * 5], [Fr(0)] * 4 + [Fr(1)])
    if lam is None or not all(l > 0 for l in lam): return 'lambda'
    if any(sum(lam[t] * P[t][i] for t in range(5)) != 0 for i in range(5)): return 'barycentric check'
    if any(d2(P[i], P[j]) > 1 for i in range(5) for j in range(i + 1, 5)): return 'contact distances'
    Z = X + Y
    if any(dot(z, z) >= R for z in Z): return 'ball'
    if any(d2(z, p) > 1 for z in Z for p in P): return 'within 1 of contacts'
    if any(d2(Z[i], Z[j]) > 1 for i in range(10) for j in range(i + 1, 10)): return 'pairwise'
    for si in range(5):
        for z in (X[si], Y[si]):
            for t in range(5):
                if t != si and not (dot(z, [V[si][k] - V[t][k] for k in range(5)]) + b[si] - b[t] > 0): return 'cell %d/%d' % (si, t)
    if any(d2(X[si], Y[si]) < T2 for si in range(5)): return 'far pairs'
    if T2 != 1: return 'T2 must equal 1'
    return None
args = [a for a in sys.argv[1:] if not a.startswith('--')]
for a in sys.argv[1:]:
    if a.startswith('--lo='): LO = Fr(a[5:])
    if a.startswith('--hi='): HI = Fr(a[5:])
ok = True; groups = {}
for f in args:
    D = json.load(open(f), parse_float=Fr, parse_int=Fr); e = check(D); ok &= e is None
    print(('VERIFIED %s  R = %.7f  frame %s' % (f, float(Fr(D['R'])), D.get('frame_label'))) if e is None else 'FAILED (%s) %s' % (e, f))
    if e is None: groups.setdefault(json.dumps([[str(t) for t in p] for p in D['contacts5']]), set()).add(D['frame_label'])
ALLOW = '--allow-incomplete' in sys.argv
for k, labs in groups.items():
    full = labs == set(FRAMES); ok &= full or ALLOW
    R0 = sum(Fr(x) ** 2 for x in json.loads(k)[0])
    print('CONFIG R ~ %.12f: frames %s -> %s' % (float(R0), sorted(labs), 'ALL FOUR EQUIVARIANT FRAMES BLOCKED' if full else 'INCOMPLETE'))
print('ALL VERIFIED' if ok else 'SOME FAILED'); sys.exit(0 if ok else 1)

