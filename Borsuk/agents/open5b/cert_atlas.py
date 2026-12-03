"""cert_atlas.py — exact certificate that the 2-frame ATLAS {aligned fan U, power diagram of the contacts}, frame and offsets chosen per K,
fails at one five-contact configuration (agent open5b): an admissible K* = 5 contacts + 10 points blocking U (offsets b0) + 10 points
blocking the power frame v_t = p_t (offsets b1), all 25 points pairwise <= 1. Input: joint2.py solution. Contacts made exact as in
cert_gen.py (A' = Pi S Pi rational symmetric, exact circumcentre); points rounded in H; unit pairs via rational unit vectors of H.
Usage: cert_atlas.py SOL.json OUT.json [DEN_BITS]"""
import sys, json, numpy as np
from fractions import Fraction as Fr
S_ = json.load(open(sys.argv[1])); out = sys.argv[2]; den = 2 ** (int(sys.argv[3]) if len(sys.argv) > 3 else 40); denA = 2 ** 30
Qm, _ = np.linalg.qr(np.vstack([np.ones(5), np.eye(5)[:4]]).T); BH = Qm[:, 1:5]
P5 = np.array(S_['P']) @ BH.T
U5 = [[Fr(int(i == t)) - Fr(1, 5) for i in range(5)] for t in range(5)]
Af = sum(np.outer(P5[t], np.array([float(x) for x in U5[t]])) for t in range(5)); Af = (Af + Af.T) / 2
Sm = [[Fr(round(Af[i][j] * denA), denA) for j in range(5)] for i in range(5)]
for i in range(5):
    for j in range(i): Sm[i][j] = Sm[j][i]
Pi = [[Fr(int(i == j)) - Fr(1, 5) for j in range(5)] for i in range(5)]
mm = lambda A, B: [[sum(A[i][k] * B[k][j] for k in range(5)) for j in range(5)] for i in range(5)]
Ap = mm(mm(Pi, Sm), Pi)
q = [[sum(Ap[i][k] * U5[t][k] for k in range(5)) for i in range(5)] for t in range(5)]
def solve(M, v):
    n = len(M); A = [row[:] + [v[i]] for i, row in enumerate(M)]
    for c in range(n):
        p = next(i for i in range(c, n) if A[i][c] != 0); A[c], A[p] = A[p], A[c]
        for i in range(n):
            if i != c and A[i][c] != 0:
                f = A[i][c] / A[c][c]; A[i] = [x - f * y for x, y in zip(A[i], A[c])]
    return [A[i][n] / A[i][i] for i in range(n)]
n2 = lambda u: sum(x * x for x in u)
c = solve([[2 * (q[t][i] - q[0][i]) for i in range(5)] for t in range(1, 5)] + [[Fr(1)] * 5], [n2(q[t]) - n2(q[0]) for t in range(1, 5)] + [Fr(0)])
P = [[q[t][i] - c[i] for i in range(5)] for t in range(5)]
R = n2(P[0])
if not (all(n2(p) == R for p in P) and all(sum(p) == 0 for p in P)): raise SystemExit('contacts')
def rat_h(v):
    qv = [Fr(round(float(t) * den), den) for t in v[:4]]; return qv + [-sum(qv)]
N0 = [Fr(1, 2), Fr(-1, 2), Fr(1, 2), Fr(-1, 2), Fr(0)]
def unit_h(w):
    t = rat_h(w); d = [a - b for a, b in zip(t, N0)]; dd = sum(x * x for x in d)
    lam = -2 * sum(n * x for n, x in zip(N0, d)) / dd; u = [n + lam * x for n, x in zip(N0, d)]
    if not (sum(u) == 0 and sum(x * x for x in u) == 1): raise SystemExit('unit')
    return u
blk = []
for f, B in enumerate(S_['blockers']):
    X5 = np.array(B['X']) @ BH.T; xs = [rat_h(X5[s]) for s in range(5)]; ys = []
    for s in range(5):
        w = X5[s + 5] - X5[s]; w = w / np.linalg.norm(w); u = unit_h(w); ys.append([a + b for a, b in zip(xs[s], u)])
    scale = np.sqrt(0.8) if f == 0 else 1.0          # frame U5 (|U5| = sqrt(4/5)) vs unit U; power frame p_t unchanged
    b = [Fr(round(float(t) * scale * den), den) for t in B['b']]
    blk.append({'frame': 'U' if f == 0 else 'contacts', 'x': [[str(t) for t in p] for p in xs], 'y': [[str(t) for t in p] for p in ys], 'b': [str(t) for t in b]})
json.dump({'model': 'H = {sum x = 0} in Q^5; atlas {U (aligned), contacts (power)}', 'R': str(R), 'contacts5': [[str(t) for t in p] for p in P],
           'blockers': blk, 'T2': '1', 'src': sys.argv[1], 'r_float': S_['r']}, open(out, 'w'))
print(out, 'R =', float(R))

