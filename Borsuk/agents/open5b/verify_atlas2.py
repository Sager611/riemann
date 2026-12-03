"""verify_atlas2.py — second exact verifier (integers over one common denominator; independent of verify_atlas.py) for the 2-frame atlas
certificates {U, contacts} (agent open5b). Checks: shape, T2 == 1 (exact JSON parsing), ordered frame labels ['U', 'contacts'], H, M symmetric (5(p_j[i] - p_i[j]) = S_i - S_j)
and PD on H (Bareiss minors, basis e_k - e_{k+1}), sphere, R range, lambda > 0 (Cramer/Bareiss signs), contacts <= 1, 20 points in the ball,
within 1 of the contacts, all 190 pairs <= 1, cells (U: Z_s - Z_t + L(b_s - b_t) > 0 in units of L; power: <Z, P_s - P_t> + L(B_s - B_t) > 0),
unit pairs. Usage: verify_atlas2.py CERT.json [...]"""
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
def run(D):
    if not (len(D['blockers']) == 2 and len(D['contacts5']) == 5 and all(len(p) == 5 for p in D['contacts5'])): return 'shape'
    if any(not (len(B['x']) == len(B['y']) == len(B['b']) == 5 and all(len(v) == 5 for v in B['x'] + B['y'])) for B in D['blockers']): return 'shape'
    if Fr(D['T2']) != 1: return 'T2 must equal 1'
    if [B.get('frame') for B in D['blockers']] != ['U', 'contacts']: return 'frame labels'
    vals = [Fr(D['R'])] + [Fr(t) for p in D['contacts5'] for t in p] + [Fr(t) for B in D['blockers'] for p in B['x'] + B['y'] for t in p] + [Fr(t) for B in D['blockers'] for t in B['b']]
    L = 1
    for v in vals: L = lcm(L, v.denominator)
    I = lambda v: int(Fr(v) * L)
    P = [[I(t) for t in p] for p in D['contacts5']]
    BL = [([[I(t) for t in p] for p in B['x']], [[I(t) for t in p] for p in B['y']], [I(t) for t in B['b']]) for B in D['blockers']]
    L2 = L * L; RL2 = Fr(D['R']) * L2
    nn = lambda u: sum(a * a for a in u); dd = lambda u, v: sum((a - b) ** 2 for a, b in zip(u, v)); dt = lambda u, v: sum(a * b for a, b in zip(u, v))
    pts = [z for X, Y, b in BL for z in X + Y]
    if any(sum(v) != 0 for v in P + pts): return 'H'
    S = [sum(P[t][i] for t in range(5)) for i in range(5)]
    if any(5 * (P[j][i] - P[i][j]) != S[i] - S[j] for i in range(5) for j in range(5)): return 'M symmetric'
    M5 = [[5 * P[j][i] - S[i] for j in range(5)] for i in range(5)]
    g = [[(1 if i == k else 0) - (1 if i == k + 1 else 0) for i in range(5)] for k in range(4)]
    G = [[sum(g[j][i] * M5[i][l] * g[k][l] for i in range(5) for l in range(5)) for k in range(4)] for j in range(4)]
    if not all(bareiss_det([r[:m] for r in G[:m]]) > 0 for m in range(1, 5)): return 'M PD'
    if not (Fr(3, 10) <= Fr(D['R']) < Fr(3, 8)): return 'R range'
    if any(nn(p) != RL2 for p in P): return 'sphere'
    A = [[P[t][i] for t in range(5)] for i in range(4)] + [[1] * 5]; dA = bareiss_det(A)
    if dA == 0: return 'affine dependence'
    for t in range(5):
        At = [[(0 if i < 4 else 1) if c == t else A[i][c] for c in range(5)] for i in range(5)]
        if bareiss_det(At) * dA <= 0: return 'lambda'
    if any(dd(P[i], P[j]) > L2 for i in range(5) for j in range(i + 1, 5)): return 'contacts > 1'
    if any(nn(z) >= RL2 for z in pts): return 'ball'
    if any(dd(z, p) > L2 for z in pts for p in P): return 'contact distance'
    if any(dd(pts[i], pts[j]) > L2 for i in range(20) for j in range(i + 1, 20)): return 'pairwise'
    for f, (X, Y, B) in enumerate(BL):
        for s in range(5):
            for z in (X[s], Y[s]):
                for t in range(5):
                    if t == s: continue
                    val = (z[s] - z[t] + B[s] - B[t]) if f == 0 else (dt(z, [P[s][k] - P[t][k] for k in range(5)]) + L * (B[s] - B[t]))
                    if val <= 0: return 'blocker %d cell %d' % (f, s)
        if any(dd(X[s], Y[s]) < L2 for s in range(5)): return 'blocker %d far pairs' % f
    return None
ok = True
for fn in sys.argv[1:]:
    e = run(json.load(open(fn), parse_float=Fr, parse_int=Fr)); ok &= e is None
    print(('VERIFIED2 ' if e is None else 'FAILED2 (%s) ' % e) + fn)
print('ALL VERIFIED2' if ok else 'SOME FAILED2'); sys.exit(0 if ok else 1)

