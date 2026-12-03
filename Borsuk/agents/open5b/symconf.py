"""symconf.py — exact S3 x S2-symmetric five-contact configuration in H (agent open5b).
p_k = a e + b w_k (k = 0, 2, 4), p_{1,3} = c e +- d s with e = (2,-3,2,-3,2), w_k = 3 e_k - (e_0 + e_2 + e_4), s = e_1 - e_3 (coefficients of
the UNNORMALISED vectors). Inputs b, d, D = a - c (rationals); c solves |p_0|^2 = |p_1|^2: 30 a^2 + 6 b^2 = 30 c^2 + 2 d^2 (linear in c).
Writes exact contacts5, R and float P (R^4 coordinates, basis BH). Usage: symconf.py b d D OUT.json"""
import sys, json, numpy as np
from fractions import Fraction as Fr
b, d, D = (Fr(x) for x in sys.argv[1:4]); out = sys.argv[4]
c = (2 * d * d - 6 * b * b - 30 * D * D) / (60 * D); a = c + D
e = [Fr(x) for x in (2, -3, 2, -3, 2)]; s = [Fr(x) for x in (0, 1, 0, -1, 0)]
def w(k): return [Fr(3 * (i == k)) - Fr(int(i in (0, 2, 4))) for i in range(5)]
P = [None] * 5
for k in (0, 2, 4): P[k] = [a * e[i] + b * w(k)[i] for i in range(5)]
P[1] = [c * e[i] + d * s[i] for i in range(5)]; P[3] = [c * e[i] - d * s[i] for i in range(5)]
R = sum(x * x for x in P[0]); assert all(sum(x * x for x in p) == R for p in P) and all(sum(p) == 0 for p in P)
Qm, _ = np.linalg.qr(np.vstack([np.ones(5), np.eye(5)[:4]]).T); BH = Qm[:, 1:5]
Pf = np.array([[float(x) for x in p] for p in P]) @ BH
d2 = [float(sum((x - y) ** 2 for x, y in zip(P[i], P[j]))) for i in range(5) for j in range(i + 1, 5)]
print(out, 'R =', float(R), 'a =', float(a), 'c =', float(c), 'max contact d2 =', max(d2))
json.dump({'R': str(R), 'r': float(R), 'abcd': [str(a), str(b), str(c), str(d)], 'contacts5': [[str(x) for x in p] for p in P], 'P': Pf.tolist()}, open(out, 'w'))

