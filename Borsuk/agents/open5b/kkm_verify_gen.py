"""kkm_verify_gen.py — exact verifier for KKM blocking certificates of the ALIGNED regular fan at general five-contact configurations
(agent open5b). Model H = {x in Q^5 : sum x = 0} (isometric to R^4), frame U_t = e_t - 1/5. Fractions only; explicit checks (no assert).
Checks:
 (H)  contacts and the ten points lie in H;
 (AL) M = sum_t p_t U_t^T is symmetric and positive definite on H (Sylvester on the Gram matrix in the basis e_k - e_4). Then for every
      orthogonal map Q of H, sum_t <Q U_t, p_t> = tr(Q^T M) <= tr(M) with equality only at Q = id (von Neumann; M nonsingular), so the
      Procrustes-aligned regular frame of the contacts is exactly U (direction scaling by 1/sqrt R does not change the maximiser);
 (A)  |p_t|^2 = R for all t; R reported (range checked by the caller via --lo/--hi as rationals); 0 = sum lam_t p_t with lam_t > 0
      (exact barycentric solve; implies affine independence via a nonsingular system); contacts pairwise <= 1; ten points strictly inside
      the ball (|z|^2 < R), within 1 of every contact, all pairwise distances <= 1 (so diam K* = 1 with the unit pairs);
 (B)  x_s, y_s strictly inside cell s of U with offsets b: <z, U_s - U_t> + b_s - b_t > 0 for t != s;
 (C)  T2 == 1 and |x_s - y_s|^2 >= T2 (unit pairs).
Usage: kkm_verify_gen.py [--lo=3/10] [--hi=3/8] CERT.json [...]"""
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
def det(M):
    A = [r[:] for r in M]; n = len(A); dt = Fr(1)
    for c in range(n):
        p = next((i for i in range(c, n) if A[i][c] != 0), None)
        if p is None: return Fr(0)
        if p != c: A[c], A[p] = A[p], A[c]; dt = -dt
        dt *= A[c][c]
        for i in range(c + 1, n):
            f = A[i][c] / A[c][c]; A[i] = [x - f * y for x, y in zip(A[i], A[c])]
    return dt
LO, HI = Fr(3, 10), Fr(3, 8)
def check(path):
    D = json.load(open(path), parse_float=Fr, parse_int=Fr); R = Fr(D['R'])
    P = [[Fr(t) for t in p] for p in D['contacts5']]
    X = [[Fr(t) for t in p] for p in D['x']]; Y = [[Fr(t) for t in p] for p in D['y']]; b = [Fr(t) for t in D['b']]; T2 = Fr(D['T2'])
    if not (len(P) == len(X) == len(Y) == len(b) == 5 and all(len(v) == 5 for v in P + X + Y)): return 'shape', None
    if any(sum(v) != 0 for v in P + X + Y): return 'hyperplane', None
    U = [[Fr(int(i == t)) - Fr(1, 5) for i in range(5)] for t in range(5)]
    M = [[sum(P[t][i] * U[t][j] for t in range(5)) for j in range(5)] for i in range(5)]
    if any(M[i][j] != M[j][i] for i in range(5) for j in range(5)): return 'M not symmetric', None
    F = [[Fr(int(i == k)) - Fr(int(i == 4)) for i in range(5)] for k in range(4)]          # basis e_k - e_4 of H
    G = [[dot(F[j], [sum(M[i][l] * F[k][l] for l in range(5)) for i in range(5)]) for k in range(4)] for j in range(4)]
    minors = [det([row[:m] for row in G[:m]]) for m in range(1, 5)]
    if not all(mi > 0 for mi in minors): return 'M not positive definite on H', None
    if not (LO <= R < HI): return 'R range', None
    if any(dot(p, p) != R for p in P): return 'contacts on sphere', None
    lam = solve([[P[t][i] for t in range(5)] for i in range(4)] + [[Fr(1)] * 5], [Fr(0)] * 4 + [Fr(1)])
    if lam is None: return 'barycentric system singular', None
    if any(sum(lam[t] * P[t][i] for t in range(5)) != 0 for i in range(5)): return 'barycentric check', None
    if not all(l > 0 for l in lam): return 'lambda > 0', None
    if any(d2(P[i], P[j]) > 1 for i in range(5) for j in range(i + 1, 5)): return 'contact distances', None
    Z = X + Y
    if any(dot(z, z) >= R for z in Z): return 'strictly inside ball', None
    if any(d2(z, p) > 1 for z in Z for p in P): return 'within 1 of contacts', None
    if any(d2(Z[i], Z[j]) > 1 for i in range(10) for j in range(i + 1, 10)): return 'pairwise <= 1', None
    for si in range(5):
        for z in (X[si], Y[si]):
            for t in range(5):
                if t != si and not (dot(z, [U[si][k] - U[t][k] for k in range(5)]) + b[si] - b[t] > 0): return 'cell %d/%d' % (si, t), None
    if any(d2(X[si], Y[si]) < T2 for si in range(5)): return 'far pairs', None
    if T2 != 1: return 'T2 must equal 1 (unit-pair witness)', None
    return None, (R, lam, minors)
args = [a for a in sys.argv[1:] if not a.startswith('--')]
for a in sys.argv[1:]:
    if a.startswith('--lo='): LO = Fr(a[5:])
    if a.startswith('--hi='): HI = Fr(a[5:])
ok = True
for f in args:
    e, info = check(f); ok &= e is None
    if e is None:
        R, lam, minors = info
        print('VERIFIED %s  R ~ %.12f  lam_min = %.4f  T2 = %s' % (f, float(R), float(min(lam)), str(json.load(open(f), parse_float=Fr, parse_int=Fr)['T2'])))
    else:
        print('FAILED (%s) %s' % (e, f))
print('ALL VERIFIED' if ok else 'SOME FAILED'); sys.exit(0 if ok else 1)

