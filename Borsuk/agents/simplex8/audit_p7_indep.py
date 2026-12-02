#!/usr/bin/env python3
"""simplex8 audit: INDEPENDENT re-implementation of the exact parts of a P7 certificate (own code, own algorithms).
 1. DMAX >= (2 - 5 r0)/(3 r0 - 1)  (edge lemma bound), all leaves inside [0, DMAX]^10.
 2. Tiling of the root box [0, DMAX]^10: leaves inside the root, pairwise disjoint interiors, total volume = root volume
    (exact integers); closed boxes with these properties cover the root (p7cert's verify uses top-down midpoint reconstruction).
 3. 'fund' leaves: some defining inequality of F = {s4 >= s5..s9, s0 >= s1, s2 >= s3} fails on the whole box.
 4. 'r' leaves: N = -V'QV positive definite by Sylvester minors (exact), b'N^{-1}b/2 < r0 via adjugate (Cramer), exact
    rationals (p7cert uses LDL').
 5. 'cert' leaves: counted only (their soundness is the certifier's; see the replay script).
Usage: audit_p7_indep.py R0 LEAVES.jsonl"""
import sys, json, time
from fractions import Fraction as F
R0S, LF = sys.argv[1], sys.argv[2]; r0 = F(R0S); t0 = time.time()
L = [json.loads(l) for l in open(LF)]
SC = 1 << 70
def toint(v):
    q = F(v) * SC; assert q.denominator == 1, 'non-dyadic endpoint'; return q.numerator
boxes = [(tuple(toint(v) for v in l['lo']), tuple(toint(v) for v in l['hi']), l['leaf']) for l in L]
dm = (2 - 5 * r0) / (3 * r0 - 1)
DM = max(max(b[1]) for b in boxes)
res = {'leaves': len(boxes)}
res['1_dmax_ok'] = F(DM, SC) >= dm and all(min(b[0]) >= 0 and max(b[1]) <= DM for b in boxes) and all(b[0][k] < b[1][k] for b in boxes for k in range(10))
# 2. tiling by volume + pairwise interior-disjointness + containment (closed boxes inside the root, disjoint interiors,
#    total volume = root volume  =>  their union is closed and dense in the root, hence equals the root)
import numpy as np
vol = sum((lambda lo, hi: __import__('math').prod(hi[k] - lo[k] for k in range(10)))(b[0], b[1]) for b in boxes)
res['2_volume_ok'] = vol == DM ** 10
LO = np.array([[float(F(v, SC)) for v in b[0]] for b in boxes]); HI = np.array([[float(F(v, SC)) for v in b[1]] for b in boxes])
assert all(F(LO[i, k]) == F(boxes[i][0][k], SC) and F(HI[i, k]) == F(boxes[i][1][k], SC) for i in range(len(boxes)) for k in range(10)), 'float conversion inexact'
nover = 0
for i in range(len(boxes) - 1):
    ov = np.all((LO[i] < HI[i + 1:]) & (LO[i + 1:] < HI[i]), axis=1)
    nover += int(ov.sum())
res['2_disjoint_ok'] = nover == 0
res['2_tiling_ok'] = res['2_volume_ok'] and res['2_disjoint_ok']
# 3. fundamental-domain leaves
def outside_F(lo, hi):
    return any(hi[4] < lo[k] for k in (5, 6, 7, 8, 9)) or hi[0] < lo[1] or hi[2] < lo[3]
res['3_fund'] = sum(1 for b in boxes if b[2] == 'fund'); res['3_fund_ok'] = all(outside_F(b[0], b[1]) for b in boxes if b[2] == 'fund')
# 4. r leaves: Sylvester + Cramer
PAIRS = [(0, 1), (0, 2), (0, 3), (0, 4), (1, 2), (1, 3), (1, 4), (2, 3), (2, 4), (3, 4)]
def det(M):
    n = len(M)
    if n == 1: return M[0][0]
    if n == 2: return M[0][0] * M[1][1] - M[0][1] * M[1][0]
    return sum((-1) ** c * M[0][c] * det([row[:c] + row[c + 1:] for row in M[1:]]) for c in range(n))
def r_ok(lo):
    q = {}
    for k, (i, j) in enumerate(PAIRS): q[(i, j)] = q[(j, i)] = 1 - F(lo[k], SC)
    Q = lambda i, j: F(0) if i == j else q[(i, j)]
    N = [[-(Q(i, j) - Q(i, 4) - Q(4, j) + Q(4, 4)) for j in range(4)] for i in range(4)]
    b = [Q(i, 4) - Q(4, 4) for i in range(4)]
    if not all(det([row[:m] for row in N[:m]]) > 0 for m in range(1, 5)): return False
    dN = det(N)
    y = []
    for c in range(4):   # Cramer: y = N^{-1} b
        Mc = [row[:c] + [b[i]] + row[c + 1:] for i, row in enumerate(N)]; y.append(det(Mc) / dN)
    return sum(b[i] * y[i] for i in range(4)) / 2 < r0
rl = [b for b in boxes if b[2] == 'r']
res['4_r'] = len(rl); res['4_r_ok'] = all(r_ok(b[0]) for b in rl)
res['5_cert'] = sum(1 for b in boxes if b[2] == 'cert')
res['other_kinds'] = sorted(set(b[2] for b in boxes) - {'fund', 'r', 'cert'})
res['sec'] = round(time.time() - t0, 1)
ok = res['1_dmax_ok'] and res['2_tiling_ok'] and res['3_fund_ok'] and res['4_r_ok'] and not res['other_kinds']
res['EXACT_PARTS'] = 'PASSED' if ok else 'FAILED'
print(json.dumps(res))
