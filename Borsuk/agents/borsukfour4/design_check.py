# Exact check of the last step of Lemma 2 (five contacts), PROOF.md section 1.
# For weights w1 >= ... >= w5 > 0, sum 1, w1 <= 0.274, w4 + w5 >= 0.26 and every partition {k,l} | {a,b,c} of the indices:
#   N = 6 [ w_k w_l (f_k+f_l) + w_a w_b (f_a+f_b) + w_a w_c (f_a+f_c) + w_b w_c (f_b+f_c) ] - sum w_i (1 + f_i) > 0,   f_i = 1/(1 - 2 w_i).
# Rational interval arithmetic with bisection in (w1, w2, w3, w4); w5 = 1 - w1 - w2 - w3 - w4.
from fractions import Fraction as F
from itertools import combinations
import sys
A, C = F(274, 1000), F(26, 100)
def lower(b):  # lower bound of N/ over the box, minimum over the ten partitions (all terms are products of positive increasing functions of w)
    lo = [x[0] for x in b]; hi = [x[1] for x in b]
    l5 = max(F(0), 1 - sum(hi)); h5 = min(1 - sum(lo), hi[3])
    if h5 <= 0 or l5 > h5: return None
    lo.append(l5); hi.append(h5)
    for i in range(4):  # ordering and the two side conditions
        if hi[i] < lo[i + 1]: return None
    if hi[3] + hi[4] < C or lo[0] > A: return None
    f = lambda w: 1 / (1 - 2 * w)
    rhs = sum(w * (1 + f(w)) for w in hi); t = {}
    for i, j in combinations(range(5), 2): t[i, j] = lo[i] * lo[j] * (f(lo[i]) + f(lo[j]))
    best = None
    for k, l in combinations(range(5), 2):
        r = [x for x in range(5) if x not in (k, l)]
        v = 6 * (t[k, l] + sum(t[p] for p in combinations(r, 2))) - rhs
        best = v if best is None or v < best else best
    return best
stack = [[(F(1, 5), A), (F(1, 10), A), (F(1, 10), A), (F(1, 10), F(1, 4))]]; n = dead = 0; least = None
while stack:
    b = stack.pop(); v = lower(b); n += 1
    if v is None: dead += 1; continue
    if v > 0: least = v if least is None or v < least else least; continue
    i = max(range(4), key=lambda j: b[j][1] - b[j][0]); m = (b[i][0] + b[i][1]) / 2
    if b[i][1] - b[i][0] < F(1, 4000): print('FAILED near', [float(x[0]) for x in b]); sys.exit(1)
    p = list(b); q = list(b); p[i] = (b[i][0], m); q[i] = (m, b[i][1]); stack += [p, q]
# the starting box contains the region: w1 >= 1/5; w4 >= (w4 + w5)/2 >= 0.13 > 1/10, so w2, w3 >= w4 > 1/10; w4 <= (w1+..+w4)/4 < 1/4
print('PROVED: cells', n, 'outside the region', dead, 'least accepted lower bound %.2e' % float(least))
