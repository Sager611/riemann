"""powverify5.py — exact verification of a powcert5.py certificate (agent low5). Independent of the search code.
Checks with Fractions: contacts on |p|^2 = R, pairwise <= 1, centre interior (lam > 0), R in [3/10, 3/8], W >= 2 sqrt(R) + 1/100;
the leaves are closed boxes inside [-W, W]^4 with total volume (2W)^4 and pairwise disjoint interiors (BSP: checked by volume +
pairwise interior-disjointness); for each leaf (lo, hi, a, x, y) (x, y rounded to 1e-12 rationals): |x|^2, |y|^2 < R,
|x - p_b|^2 <= 1, |y - p_b|^2 <= 1, |x - y|^2 >= 1 and for every b != a:
|x - p_b|^2 - |x - p_a|^2 >= hi_b - lo_a and the same for y (w_0 = 0: lo_0 = hi_0 = 0).
Usage: powverify5.py CERT.json"""
import sys, json, itertools
from fractions import Fraction as Fr
C = json.load(open(sys.argv[1])); R = Fr(C['R']); W = Fr(C['W'])
P = [[Fr(t) for t in p] for p in C['contacts']]
def d2(u, v):
    if len(u) != 4 or len(v) != 4: raise SystemExit('FAILED: a point is not in R^4')
    return sum((a - b) ** 2 for a, b in zip(u, v))
# structural checks (unconditional, no asserts: valid under python -O)
ok = len(P) == 5 and all(len(p) == 4 for p in P)
if not ok: raise SystemExit('FAILED: need exactly five contacts in R^4')
ok &= all(sum(t * t for t in p) == R for p in P) and all(d2(P[a], P[b]) <= 1 for a in range(5) for b in range(5))
ok &= Fr(3, 10) <= R <= Fr(3, 8)
ok &= (W - Fr(1, 100)) >= 0 and ((W - Fr(1, 100)) / 2) ** 2 >= R      # W >= 2 sqrt(R) + 1/100
M = [[P[a][i] for a in range(5)] + [Fr(0)] for i in range(4)] + [[Fr(1)] * 5 + [Fr(1)]]
for c in range(5):
    piv = next(i for i in range(c, 5) if M[i][c] != 0); M[c], M[piv] = M[piv], M[c]
    for i in range(5):
        if i != c and M[i][c] != 0:
            f = M[i][c] / M[c][c]; M[i] = [M[i][j] - f * M[c][j] for j in range(6)]
lam = [M[i][5] / M[i][i] for i in range(5)]
ok &= all(l > 0 for l in lam)
print('contacts/R/W/lambda ok:', ok, ' R =', float(R), ' lam =', [round(float(l), 4) for l in lam])
vol = Fr(0); boxes = []
for k, leaf in enumerate(C['leaves']):
    if not (isinstance(leaf, list) and len(leaf) == 5): print('LEAF MALFORMED', k); ok = False; continue
    lo, hi, a, x, y = leaf
    if not (isinstance(a, int) and 0 <= a <= 4 and len(lo) == 5 and len(hi) == 5 and len(x) == 4 and len(y) == 4):
        print('LEAF MALFORMED', k); ok = False; continue
    lo = [Fr(t) for t in lo]; hi = [Fr(t) for t in hi]
    if not (lo[0] == 0 and hi[0] == 0 and all(-W <= lo[i] <= hi[i] <= W for i in range(1, 5))):
        print('LEAF OUT OF RANGE', k); ok = False; continue
    v = Fr(1)
    for i in range(1, 5): v *= hi[i] - lo[i]
    vol += v; boxes.append((lo, hi))
    xq = [Fr(round(t * 10 ** 12), 10 ** 12) for t in x]; yq = [Fr(round(t * 10 ** 12), 10 ** 12) for t in y]
    good = sum(t * t for t in xq) < R and sum(t * t for t in yq) < R
    good &= all(d2(xq, p) <= 1 and d2(yq, p) <= 1 for p in P)
    good &= d2(xq, yq) >= 1
    for b in range(5):
        if b == a: continue
        need = hi[b] - lo[a]
        good &= d2(xq, P[b]) - d2(xq, P[a]) >= need and d2(yq, P[b]) - d2(yq, P[a]) >= need
    if not good: print('LEAF FAILED', k); ok = False
full = (2 * W) ** 4
print('leaves', len(boxes), 'volume ok', vol == full)
ok &= vol == full
# interior-disjointness: sort-and-sweep on dimension 1 (exact)
boxes.sort(key=lambda b: b[0][1]); disj = True
for i in range(len(boxes)):
    for j in range(i + 1, len(boxes)):
        if boxes[j][0][1] >= boxes[i][1][1]: break
        if all(boxes[i][0][d] < boxes[j][1][d] and boxes[j][0][d] < boxes[i][1][d] for d in range(1, 5)): disj = False; print('OVERLAP', i, j); break
    if not disj: break
ok &= disj
print('CERTIFICATE', 'VERIFIED' if ok else 'FAILED')
