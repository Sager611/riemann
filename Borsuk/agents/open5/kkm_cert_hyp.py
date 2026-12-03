"""kkm_cert_hyp.py — exact KKM blocking certificate for the ALIGNED frame at a D5-symmetric configuration (agent open5).
Hyperplane model H = {x in Q^5 : sum x = 0}. Input: d5conf.py output (exact contacts5, frame5, C params, float basis) and a kkm_block.py
solution in R^4 coordinates (frame 'given', KKM_SLACK > 0). Points are mapped to H, rounded (4 coordinates to /2^DEN, the 5th = -sum), y_s =
x_s + u_s with u_s a rational unit vector of H (second intersection of the line N0 -> target with the unit sphere of H, N0 = (1,-1,1,-1,0)/2),
so |x_s - y_s| = 1 exactly; offsets rounded. Check with kkm_verify_hyp.py.  Usage: kkm_cert_hyp.py CONF.json SOL.json OUT.json [DEN]"""
import sys, json, numpy as np
from fractions import Fraction as Fr
C = json.load(open(sys.argv[1])); S = json.load(open(sys.argv[2])); out = sys.argv[3]; den = 2 ** (int(sys.argv[4]) if len(sys.argv) > 4 else 40)
B = np.array(C['basis']); X4 = np.array(S['X']); X5 = X4 @ B.T
def rat_h(v):
    q = [Fr(round(float(t) * den), den) for t in v[:4]]; return q + [-sum(q)]
N0 = [Fr(1, 2), Fr(-1, 2), Fr(1, 2), Fr(-1, 2), Fr(0)]
def unit_h(w):
    t = rat_h(w); d = [a - b for a, b in zip(t, N0)]; dd = sum(x * x for x in d)
    lam = -2 * sum(n * x for n, x in zip(N0, d)) / dd
    u = [n + lam * x for n, x in zip(N0, d)]
    assert sum(u) == 0 and sum(x * x for x in u) == 1
    return u
xs = [rat_h(X5[s]) for s in range(5)]; ys = []
for s in range(5):
    w = X5[s + 5] - X5[s]; w = w / np.linalg.norm(w); u = unit_h(w); ys.append([a + b for a, b in zip(xs[s], u)])
sc = float(C.get('frame_scale', 1.0))          # exact frame = sc * float frame  ->  offsets scale by sc
b = [Fr(round(float(t) * sc * den), den) for t in S['b']]
json.dump({'model': 'hyperplane sum x = 0 in Q^5', 'R': C['R'], 'contacts5': C['contacts5'], 'frame5': C['frame5'], 'frame_label': C.get('frame_label', '+1+1'), 'C': C['C'],
           'x': [[str(t) for t in p] for p in xs], 'y': [[str(t) for t in p] for p in ys], 'b': [str(t) for t in b], 'T2': '1',
           'src': [sys.argv[1], sys.argv[2]], 'tau_float': S['tau'], 'gamma_float': S['gamma']}, open(out, 'w'))
print(out)
