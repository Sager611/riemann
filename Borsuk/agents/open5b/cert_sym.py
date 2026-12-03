"""cert_sym.py — exact KKM certificate for one S3 x S2-equivariant frame at an exact symmetric configuration (agent open5b).
Points rounded in H (den 2^DEN), y_s = x_s + rational unit vector of H; frame stored exactly: f_k = 2 (sa e + 5 sb w_k) (k = 0,2,4),
f_{1,3} = 3 (-sa e +- 5 s) (norm sqrt 720); offsets b5 = sqrt(720) * b4 rounded. Usage: cert_sym.py CONF.json SOL.json OUT.json [DEN]"""
import sys, json, numpy as np
from fractions import Fraction as Fr
C = json.load(open(sys.argv[1])); S = json.load(open(sys.argv[2])); out = sys.argv[3]; den = 2 ** (int(sys.argv[4]) if len(sys.argv) > 4 else 40)
Qm, _ = np.linalg.qr(np.vstack([np.ones(5), np.eye(5)[:4]]).T); BH = Qm[:, 1:5]
X5 = np.array(S['X']) @ BH.T
sa, sb = int(S['frame'][:2]), int(S['frame'][2:])
e = [2, -3, 2, -3, 2]; s = [0, 1, 0, -1, 0]
def w(k): return [3 * (i == k) - int(i in (0, 2, 4)) for i in range(5)]
F = [None] * 5
for k in (0, 2, 4): F[k] = [2 * (sa * e[i] + 5 * sb * w(k)[i]) for i in range(5)]
F[1] = [3 * (-sa * e[i] + 5 * s[i]) for i in range(5)]; F[3] = [3 * (-sa * e[i] - 5 * s[i]) for i in range(5)]
Vf = np.array(F, float) @ BH; Vf /= np.linalg.norm(Vf, axis=1, keepdims=True)
if np.abs(Vf - np.array(S['V'])).max() > 1e-9: raise SystemExit('frame mismatch')
def rat_h(v):
    q = [Fr(round(float(t) * den), den) for t in v[:4]]; return q + [-sum(q)]
N0 = [Fr(1, 2), Fr(-1, 2), Fr(1, 2), Fr(-1, 2), Fr(0)]
def unit_h(wv):
    t = rat_h(wv); dd = [x - y for x, y in zip(t, N0)]; n2 = sum(x * x for x in dd)
    lam = -2 * sum(n * x for n, x in zip(N0, dd)) / n2
    u = [n + lam * x for n, x in zip(N0, dd)]
    if not (sum(u) == 0 and sum(x * x for x in u) == 1): raise SystemExit('unit')
    return u
xs = [rat_h(X5[k]) for k in range(5)]; ys = []
for k in range(5):
    d = X5[k + 5] - X5[k]; d /= np.linalg.norm(d); u = unit_h(d); ys.append([x + y for x, y in zip(xs[k], u)])
b5 = [Fr(round(float(t) * np.sqrt(720) * den), den) for t in S['b']]
json.dump({'model': 'H = {sum x = 0} in Q^5; S3 x S2-symmetric contacts; equivariant frame (sa, sb)', 'R': C['R'], 'abcd': C['abcd'],
           'contacts5': C['contacts5'], 'frame_label': S['frame'], 'frame5': [[str(x) for x in f] for f in F],
           'x': [[str(t) for t in p] for p in xs], 'y': [[str(t) for t in p] for p in ys], 'b': [str(t) for t in b5], 'T2': '1',
           'src': [sys.argv[1], sys.argv[2]], 'tau_float': S['tau']}, open(out, 'w'))
print(out)

