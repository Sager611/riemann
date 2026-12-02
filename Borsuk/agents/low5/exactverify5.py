"""exactverify5.py — exact verification that a JSON set (exactify5.py format) is an admissible FIVE-contact set (agent low5).
Checks in exact integer/rational arithmetic: five contacts on |p|^2 = R, pairwise |p_a - p_b|^2 <= 1, o = sum lam_a p_a with all
lam_a > 0 (exact solve; affinely independent), R in [3/10, 3/8]; points strictly inside the ball (|x|^2 < R: so the contacts are
exactly p_1..p_5 and there is no 3-/4-contact representation), |x - p_a|^2 <= 1, all pairwise |x - y|^2 <= 1 (int64, exact).
Prints VERIFIED or FAILED plus the diameter^2 (max over all pairs, exact rational). Usage: exactverify5.py SET.json"""
import sys, json, numpy as np
from fractions import Fraction as Fr
D = json.load(open(sys.argv[1])); R = Fr(D['R']); P = [[Fr(t) for t in p] for p in D['contacts']]; S = int(D['SCALE'])
Y = np.array(D['points'], dtype=np.int64); ok = True; why = []
if not (len(P) == 5 and all(len(p) == 4 for p in P) and Y.ndim == 2 and Y.shape[1] == 4): print('FAILED: shape'); sys.exit(1)
if not (Fr(3, 10) <= R <= Fr(3, 8)): ok = False; why.append('R range')
if not all(sum(t * t for t in p) == R for p in P): ok = False; why.append('contact radius')
if not all(sum((P[a][i] - P[b][i]) ** 2 for i in range(4)) <= 1 for a in range(5) for b in range(a + 1, 5)): ok = False; why.append('contact distances')
# barycentric weights: solve [P^T; 1] lam = [0; 1] exactly (Gauss-Jordan over Fractions)
M = [[P[a][i] for a in range(5)] + [Fr(0)] for i in range(4)] + [[Fr(1)] * 5 + [Fr(1)]]
for c in range(5):
    piv = next((rr for rr in range(c, 5) if M[rr][c] != 0), None)
    if piv is None: ok = False; why.append('affinely dependent'); break
    M[c], M[piv] = M[piv], M[c]; pv = M[c][c]; M[c] = [t / pv for t in M[c]]
    for rr in range(5):
        if rr != c and M[rr][c] != 0: f = M[rr][c]; M[rr] = [a - f * b for a, b in zip(M[rr], M[c])]
lam = [M[i][5] for i in range(5)]
if not all(l > 0 for l in lam): ok = False; why.append('o not interior')
# points: integer coordinates over S
n2 = (Y * Y).sum(1)
if Y.max(initial=0) >= 2 ** 29 or Y.min(initial=0) <= -2 ** 29: ok = False; why.append('coordinate range')
if not all(Fr(int(v), S * S) < R for v in n2): ok = False; why.append('point on/outside sphere')
for p in P:
    for y in Y:
        if sum((Fr(int(y[i]), S) - p[i]) ** 2 for i in range(4)) > 1: ok = False; why.append('point-contact > 1'); break
mx = 0
for s0 in range(0, len(Y), 512):
    Dl = ((Y[s0:s0 + 512, None, :] - Y[None, :, :]) ** 2).sum(2)
    mx = max(mx, int(Dl.max(initial=0)))
if mx > S * S: ok = False; why.append('point pair > 1')
print(json.dumps({'set': sys.argv[1], 'n_points': len(Y), 'lam_min': float(min(lam)), 'max_pair_d2': float(Fr(mx, S * S)), 'verdict': 'VERIFIED' if ok else 'FAILED ' + ','.join(why)}))
