"""verify_atlas.py — exact verifier (Fractions; explicit checks, no assert) for 2-frame ATLAS certificates (agent open5b): the rule "choose
per K one of the frames {U (aligned fan), the contacts (power diagram)} and its offsets" fails on K* = contacts + both blockers iff each
frame is KKM-blocked inside K* (Theorem KKM (iii) per frame; the union must be admissible). Checks:
 shape; H; T2 == 1 (JSON numbers parsed exactly); M = sum_t p_t U_t^T symmetric PD on H (Lemma AL': aligned frame = U); |p_t|^2 = R,
 3/10 <= R < 3/8; lambda > 0; contacts pairwise <= 1; all 20 points strictly inside the ball, within 1 of every contact, ALL 190 pairwise
 distances <= 1; blocker 0: x_s, y_s strictly inside cell s of U: z_s - z_t + b_s - b_t > 0 (U_s - U_t = e_s - e_t); blocker 1: strictly
 inside cell s of the power frame: <z, p_s - p_t> + b_s - b_t > 0; |x_s - y_s|^2 >= 1 in both blockers.
Usage: verify_atlas.py CERT.json [...]"""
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
def check(D):
    if not (isinstance(D.get('blockers'), list) and len(D['blockers']) == 2 and len(D['contacts5']) == 5 and all(len(p) == 5 for p in D['contacts5'])): return 'shape'
    for B in D['blockers']:
        if not (len(B['x']) == len(B['y']) == len(B['b']) == 5 and all(len(v) == 5 for v in B['x'] + B['y'])): return 'shape'
    if [B['frame'] for B in D['blockers']] != ['U', 'contacts']: return 'frame labels'
    R = Fr(D['R']); T2 = Fr(D['T2'])
    if T2 != 1: return 'T2 must equal 1'
    P = [[Fr(t) for t in p] for p in D['contacts5']]
    BL = [([[Fr(t) for t in p] for p in B['x']], [[Fr(t) for t in p] for p in B['y']], [Fr(t) for t in B['b']]) for B in D['blockers']]
    allpts = [z for X, Y, b in BL for z in X + Y]
    if any(sum(v) != 0 for v in P + allpts): return 'hyperplane'
    U = [[Fr(int(i == t)) - Fr(1, 5) for i in range(5)] for t in range(5)]
    M = [[sum(P[t][i] * U[t][j] for t in range(5)) for j in range(5)] for i in range(5)]
    if any(M[i][j] != M[j][i] for i in range(5) for j in range(5)): return 'M not symmetric'
    F = [[Fr(int(i == k)) - Fr(int(i == 4)) for i in range(5)] for k in range(4)]
    G = [[dot(F[j], [sum(M[i][l] * F[k][l] for l in range(5)) for i in range(5)]) for k in range(4)] for j in range(4)]
    if not all(det([row[:m] for row in G[:m]]) > 0 for m in range(1, 5)): return 'M not PD on H'
    if not (Fr(3, 10) <= R < Fr(3, 8)): return 'R range'
    if any(dot(p, p) != R for p in P): return 'sphere'
    lam = solve([[P[t][i] for t in range(5)] for i in range(4)] + [[Fr(1)] * 5], [Fr(0)] * 4 + [Fr(1)])
    if lam is None or not all(l > 0 for l in lam): return 'lambda'
    if any(sum(lam[t] * P[t][i] for t in range(5)) != 0 for i in range(5)): return 'barycentric'
    if any(d2(P[i], P[j]) > 1 for i in range(5) for j in range(i + 1, 5)): return 'contact distances'
    if any(dot(z, z) >= R for z in allpts): return 'ball'
    if any(d2(z, p) > 1 for z in allpts for p in P): return 'within 1 of contacts'
    if any(d2(allpts[i], allpts[j]) > 1 for i in range(20) for j in range(i + 1, 20)): return 'pairwise (190 pairs)'
    for f, (X, Y, b) in enumerate(BL):
        V = U if f == 0 else P
        for s in range(5):
            for z in (X[s], Y[s]):
                for t in range(5):
                    if t != s and not (dot(z, [V[s][k] - V[t][k] for k in range(5)]) + b[s] - b[t] > 0): return 'blocker %d cell %d/%d' % (f, s, t)
        if any(d2(X[s], Y[s]) < T2 for s in range(5)): return 'blocker %d far pairs' % f
    return None
ok = True
for fn in [a for a in sys.argv[1:] if not a.startswith('--')]:
    D = json.load(open(fn), parse_float=Fr, parse_int=Fr); e = check(D); ok &= e is None
    print(('VERIFIED %s  R ~ %.12f' % (fn, float(Fr(D['R'])))) if e is None else 'FAILED (%s) %s' % (e, fn))
print('ALL VERIFIED' if ok else 'SOME FAILED'); sys.exit(0 if ok else 1)

