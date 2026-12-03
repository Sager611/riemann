"""kkm_verify_hyp.py — exact verifier for KKM blocking certificates of the ALIGNED frame at D5-symmetric configurations (agent open5).
Model: H = {x in Q^5 : sum x = 0} (isometric to R^4). Fractions only, explicit checks (no assert). Checks:
 (H)  every contact, frame vector and point lies in H;
 (AL) contacts5[t] = s C U_t with C = I + a(S + S^-1) + b(S^2 + S^-2) (S cyclic shift), 2|a| + 2|b| < 1 (C positive definite on H), and
      frame5 is one of the four D5-equivariant regular frames (up to scale): +U, -U (U_t = e_t - 1/5; +U is the Procrustes-aligned frame),
      +F, -F (F_t = e_{t+1} + e_{t-1} - e_{t+2} - e_{t-2} = sqrt5 (P1 - P2) U_t); its Gram matrix is checked to be regular;
 (A)  |p_t|^2 = R in [3/10, 3/8); sum_t p_t = 0 (lambda_t = 1/5 > 0); the contact differences have rank 4 (affinely independent);
      contacts pairwise <= 1; the ten points strictly inside the ball, within 1 of every contact, all 105 pairwise distances <= 1;
 (B)  x_s, y_s strictly inside cell s: <z, v_s - v_t> + b_s - b_t > 0 for t != s;
 (C)  |x_s - y_s|^2 >= T2.
Usage: kkm_verify_hyp.py CERT.json [...]"""
import sys, json
from fractions import Fraction as Fr
def dot(u, v): return sum(a * b for a, b in zip(u, v))
def d2(u, v): return sum((a - b) ** 2 for a, b in zip(u, v))
def rank(rows):
    M = [r[:] for r in rows]; rk = 0; ncol = len(M[0])
    for c in range(ncol):
        p = next((i for i in range(rk, len(M)) if M[i][c] != 0), None)
        if p is None: continue
        M[rk], M[p] = M[p], M[rk]
        for i in range(len(M)):
            if i != rk and M[i][c] != 0:
                f = M[i][c] / M[rk][c]; M[i] = [x - f * y for x, y in zip(M[i], M[rk])]
        rk += 1
    return rk
def check(path):
    D = json.load(open(path)); R = Fr(D['R'])
    P = [[Fr(t) for t in p] for p in D['contacts5']]; V = [[Fr(t) for t in p] for p in D['frame5']]
    X = [[Fr(t) for t in p] for p in D['x']]; Y = [[Fr(t) for t in p] for p in D['y']]; b = [Fr(t) for t in D['b']]; T2 = Fr(D['T2'])
    a, bb, s = (Fr(t) for t in D['C'])
    if not (len(P) == len(V) == len(X) == len(Y) == len(b) == 5 and all(len(v) == 5 for v in P + V + X + Y)): return 'shape'
    if any(sum(v) != 0 for v in P + V + X + Y): return 'hyperplane'
    U = [[Fr(int(i == t)) - Fr(1, 5) for i in range(5)] for t in range(5)]
    Fm = [[Fr(int(i == (t + 1) % 5) + int(i == (t - 1) % 5) - int(i == (t + 2) % 5) - int(i == (t - 2) % 5)) for i in range(5)] for t in range(5)]
    cands = {'+U': U, '-U': [[-x for x in u] for u in U], '+F': Fm, '-F': [[-x for x in u] for u in Fm]}
    lab = next((k for k, W in cands.items() if V == W), None)
    if lab is None: return 'frame is not one of the four D5-equivariant regular frames'
    G = [[dot(V[i], V[j]) for j in range(5)] for i in range(5)]
    if not (all(G[i][i] == G[0][0] for i in range(5)) and all(4 * G[i][j] == -G[0][0] for i in range(5) for j in range(5) if i != j)): return 'frame not regular'
    LAB[0] = lab
    Cm = [[Fr(0)] * 5 for _ in range(5)]
    for i in range(5):
        Cm[i][i] += 1
        for d, c in ((1, a), (4, a), (2, bb), (3, bb)): Cm[i][(i + d) % 5] += c
    if not (2 * abs(a) + 2 * abs(bb) < 1 and s > 0): return 'C not positive definite on H / s <= 0'
    if any(P[t] != [s * sum(Cm[i][k] * U[t][k] for k in range(5)) for i in range(5)] for t in range(5)): return 'contacts != s C U_t'
    if not (Fr(3, 10) <= R < Fr(3, 8)): return 'R range'
    if any(dot(p, p) != R for p in P): return 'contacts on sphere'
    if any(sum(P[t][i] for t in range(5)) != 0 for i in range(5)): return 'centre (lambda = 1/5)'
    if rank([[P[t][i] - P[4][i] for i in range(5)] for t in range(4)]) != 4: return 'affine independence'
    if any(d2(P[i], P[j]) > 1 for i in range(5) for j in range(i + 1, 5)): return 'contact distances'
    Z = X + Y
    if any(dot(z, z) >= R for z in Z): return 'strictly inside ball'
    if any(d2(z, p) > 1 for z in Z for p in P): return 'within 1 of contacts'
    if any(d2(Z[i], Z[j]) > 1 for i in range(10) for j in range(i + 1, 10)): return 'pairwise <= 1'
    for si in range(5):
        for z in (X[si], Y[si]):
            for t in range(5):
                if t != si and not (dot(z, [V[si][k] - V[t][k] for k in range(5)]) + b[si] - b[t] > 0): return 'cell %d/%d' % (si, t)
    if any(d2(X[si], Y[si]) < T2 for si in range(5)): return 'far pairs'
    if not (0 < T2 <= 1): return 'T2 range'
    return None
ok = True
LAB = [None]
for f in sys.argv[1:]:
    LAB[0] = None; e = check(f); ok &= e is None
    D = json.load(open(f))
    print(('VERIFIED ' if e is None else 'FAILED (' + e + ') ') + f + ('  R = %.6f, a = %s, b = %s, frame %s, T2 = %s' % (float(Fr(D['R'])), D['C'][0], D['C'][1], LAB[0], D['T2']) if e is None else ''))
print('ALL VERIFIED' if ok else 'SOME FAILED'); sys.exit(0 if ok else 1)
