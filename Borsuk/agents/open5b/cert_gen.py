"""cert_gen.py — exact KKM blocking certificate for the ALIGNED regular fan at a general five-contact configuration (agent open5b).
Model H = {x in Q^5 : sum x = 0} (isometric to R^4), frame U_t = e_t - 1/5. Input: a joint.py solution (R^4 coordinates in the basis BH).
Contacts: A' = Pi S Pi with S a rational symmetric rounding of A = sum_t p_t U_t^T (so A' is symmetric and maps H to H), q_t = A' U_t,
p_t = q_t - c with c in H the exact circumcentre of the q_t (rational): all |p_t|^2 = R exactly and sum_t p_t U_t^T = A' (symmetric, PD on
H if close to the float one) => the Procrustes-aligned frame is exactly U. Points rounded in H (den 2^DEN), y_s = x_s + u_s with u_s a
rational unit vector of H (stereographic from N0), offsets b5 = sqrt(4/5) b4 rounded. Check with kkm_verify_gen.py.
Usage: cert_gen.py SOL.json OUT.json [DEN_BITS_POINTS] [DEN_BITS_A]"""
import sys, json, numpy as np
from fractions import Fraction as Fr
S_ = json.load(open(sys.argv[1])); out = sys.argv[2]
den = 2 ** (int(sys.argv[3]) if len(sys.argv) > 3 else 40); denA = 2 ** (int(sys.argv[4]) if len(sys.argv) > 4 else 30)
Qm, _ = np.linalg.qr(np.vstack([np.ones(5), np.eye(5)[:4]]).T); BH = Qm[:, 1:5]
P4 = np.array(S_['P']); X4 = np.array(S_['X']); b4 = np.array(S_['b'])
P5 = P4 @ BH.T; X5 = X4 @ BH.T
U5 = [[Fr(int(i == t)) - Fr(1, 5) for i in range(5)] for t in range(5)]
Af = sum(np.outer(P5[t], np.array([float(x) for x in U5[t]])) for t in range(5)); Af = (Af + Af.T) / 2
S = [[Fr(round(Af[i][j] * denA), denA) for j in range(5)] for i in range(5)]
for i in range(5):
    for j in range(i): S[i][j] = S[j][i]
Pi = [[Fr(int(i == j)) - Fr(1, 5) for j in range(5)] for i in range(5)]
mm = lambda A, B: [[sum(A[i][k] * B[k][j] for k in range(5)) for j in range(5)] for i in range(5)]
Ap = mm(mm(Pi, S), Pi)
q = [[sum(Ap[i][k] * U5[t][k] for k in range(5)) for i in range(5)] for t in range(5)]
# circumcentre c in H: 2<q_t - q_0, c> = |q_t|^2 - |q_0|^2 (t = 1..4), sum c = 0
def solve(M, v):
    n = len(M); A = [row[:] + [v[i]] for i, row in enumerate(M)]
    for c in range(n):
        p = next(i for i in range(c, n) if A[i][c] != 0); A[c], A[p] = A[p], A[c]
        for i in range(n):
            if i != c and A[i][c] != 0:
                f = A[i][c] / A[c][c]; A[i] = [x - f * y for x, y in zip(A[i], A[c])]
    return [A[i][n] / A[i][i] for i in range(n)]
n2 = lambda u: sum(x * x for x in u)
Mrows = [[2 * (q[t][i] - q[0][i]) for i in range(5)] for t in range(1, 5)] + [[Fr(1)] * 5]
rhs = [n2(q[t]) - n2(q[0]) for t in range(1, 5)] + [Fr(0)]
c = solve(Mrows, rhs)
P = [[q[t][i] - c[i] for i in range(5)] for t in range(5)]
R = n2(P[0]); assert all(n2(p) == R for p in P) and all(sum(p) == 0 for p in P)
def rat_h(v):
    qv = [Fr(round(float(t) * den), den) for t in v[:4]]; return qv + [-sum(qv)]
N0 = [Fr(1, 2), Fr(-1, 2), Fr(1, 2), Fr(-1, 2), Fr(0)]
def unit_h(w):
    t = rat_h(w); d = [a - b for a, b in zip(t, N0)]; dd = sum(x * x for x in d)
    lam = -2 * sum(n * x for n, x in zip(N0, d)) / dd
    u = [n + lam * x for n, x in zip(N0, d)]
    if not (sum(u) == 0 and sum(x * x for x in u) == 1): raise SystemExit('unit vector failed')
    return u
xs = [rat_h(X5[s]) for s in range(5)]; ys = []
for s in range(5):
    w = X5[s + 5] - X5[s]; w = w / np.linalg.norm(w); u = unit_h(w); ys.append([a + b for a, b in zip(xs[s], u)])
b5 = [Fr(round(float(t) * np.sqrt(0.8) * den), den) for t in b4]
json.dump({'model': 'hyperplane sum x = 0 in Q^5; frame U_t = e_t - 1/5', 'R': str(R), 'contacts5': [[str(t) for t in p] for p in P],
           'x': [[str(t) for t in p] for p in xs], 'y': [[str(t) for t in p] for p in ys], 'b': [str(t) for t in b5], 'T2': '1',
           'src': sys.argv[1], 'r_float': S_['r'], 'info': S_.get('info')}, open(out, 'w'))
print(out, 'R =', float(R))

