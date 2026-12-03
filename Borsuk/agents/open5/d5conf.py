"""d5conf.py — D5-symmetric five-contact configurations with an EXACTLY known aligned frame (agent open5).
Hyperplane model H = {x in R^5 : sum x = 0} (isometric to R^4). Regular frame U_t = e_t - 1/5 (rational). Contacts P_t = s * C U_t with C a
rational symmetric circulant (c0, c1, c2, c2, c1) = I + a (S + S^-1) + b (S^2 + S^-2) (S the cyclic shift); C commutes with the projection,
is positive definite on H when 2|a| + 2|b| < 1, so P_t = H U_t with H = sC symmetric PD and the Procrustes alignment of the regular frame to
the contacts is the identity: the aligned (selected) frame is exactly U. All |P_t|^2 are equal (cyclic symmetry), lambda_t = 1/5.
Writes {R, contacts5 (fraction strings), frame5, P (float, R^4 coords via an orthonormal basis), V (float frame, R^4), r} .
Usage: d5conf.py a b s OUT.json   (a, b, s rationals as strings)"""
import sys, json, numpy as np
from fractions import Fraction as Fr
a, b, s = Fr(sys.argv[1]), Fr(sys.argv[2]), Fr(sys.argv[3]); out = sys.argv[4]
n = 5
C = [[Fr(0)] * n for _ in range(n)]
for i in range(n):
    C[i][i] = Fr(1)
    for d, c in ((1, a), (n - 1, a), (2, b), (n - 2, b)): C[i][(i + d) % n] += c
U = [[Fr(int(i == t)) - Fr(1, 5) for i in range(n)] for t in range(n)]
P = [[s * sum(C[i][k] * U[t][k] for k in range(n)) for i in range(n)] for t in range(n)]
R = sum(x * x for x in P[0]); assert all(sum(x * x for x in p) == R for p in P) and all(sum(p) == 0 for p in P)
assert 2 * abs(a) + 2 * abs(b) < 1
d2 = lambda u, v: sum((x - y) ** 2 for x, y in zip(u, v))
md = max(d2(P[i], P[j]) for i in range(5) for j in range(i + 1, 5))
# orthonormal basis of H (float) for R^4 coordinates
Bm = np.linalg.qr(np.vstack([np.eye(5)[:4] - 0.2]).T)[0]     # 5x4, columns span H
Bm = np.linalg.qr(np.eye(5) - 0.2)[0][:, :4]
Pf = np.array([[float(x) for x in p] for p in P]) @ Bm; Vf = np.array([[float(x) for x in u] for u in U]) @ Bm
print(out, 'R =', float(R), 'max contact dist^2 =', float(md), 'min =', float(min(d2(P[i], P[j]) for i in range(5) for j in range(i + 1, 5))))
json.dump({'R': str(R), 'r': float(R), 'contacts5': [[str(x) for x in p] for p in P], 'frame5': [[str(x) for x in u] for u in U],
           'C': [str(a), str(b), str(s)], 'P': Pf.tolist(), 'V': Vf.tolist(), 'basis': Bm.tolist()}, open(out, 'w'))
