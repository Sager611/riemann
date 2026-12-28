# Exact check (rational arithmetic) that the boxes of boxes.txt cover the regions of contact triples of PROOF.md, section 7:
#   R0 <= r <= R1, 0 <= beta <= B, gaps g1 = phi2 >= g2 = phi3 - phi2 >= g3 = 360 - phi3, sin^2 beta + cos^2 beta cos g_i >= 1 - 1/(2r)
#   mode 4: sin B = 1/3.   mode 5: sin B = 1/sqrt 6, and beyond sin beta = 13/37 only the balanced triples of Lemma 2 (b), (c).
# usage: python cover_check.py boxes.txt R0 R1 mode      one box per line: r0 r1 beta0 beta1 phi20 phi21 phi30 phi31 (decimals, degrees)
import sys
from fractions import Fraction as F
PI_LO, PI_HI, EPS = F(314159265358979, 10**14), F(314159265358980, 10**14), F(1, 10**9)

def cosine(x):  # value of the Taylor polynomial, error < 1e-11 for 0 <= x <= 7
    x = F(round(x * 10**13), 10**13); s = t = F(1); k = 0
    while k < 24 or t > F(1, 10**13):
        k += 2; t = F(round(t * x * x / (k * (k - 1)) * 10**20), 10**20); s += -t if k % 4 == 2 else t
    return s
memo = {}
def cos_hi(d):  # upper and lower bounds of cos(d degrees), 0 <= d <= 180
    if ('h', d) not in memo: memo['h', d] = min(F(1), cosine(d * PI_LO / 180) + EPS)
    return memo['h', d]
def cos_lo(d):
    if ('l', d) not in memo: memo['l', d] = max(F(-1), cosine(d * PI_HI / 180) - EPS)
    return memo['l', d]
def sin2_lo(d): return max(F(0), cos_lo(90 - d)) ** 2
def sin2_hi(d): return cos_hi(90 - d) ** 2

STEPS = [(F(1, 3), F(1, 3), True)] + [(F(274 + k, 1000), F(275 + k, 1000), False) for k in range(66)]
def unbalanced(c):  # sin^2 beta + cos^2 beta |sum mu_i u_i|^2 > 1/6 for all admissible weights: (1/3,1/3,1/3) and (w,(1-w)/2,(1-w)/2), 0.274 <= w <= 0.34, any order
    r0, r1, b0, b1, p0, p1, q0, q1 = c; s = sin2_lo(b0); g = [cos_lo(min(F(180), x)) for x in (p1, q1 - p0, 360 - q0)]
    for w0, w1, eq in STEPS:
        for t in range(1 if eq else 3):
            lo = [F(1, 3)] * 3 if eq else [w0 if i == t else (1 - w1) / 2 for i in range(3)]; hi = [F(1, 3)] * 3 if eq else [w1 if i == t else (1 - w0) / 2 for i in range(3)]
            G = sum(x * x for x in lo)
            for (i, j), x in zip(((0, 1), (1, 2), (2, 0)), g): G += 2 * x * (hi[i] * hi[j] if x < 0 else lo[i] * lo[j])
            if s + (1 - s) * min(F(1), max(F(0), G)) <= F(1, 6): return False
    return True

def excluded(c):
    r0, r1, b0, b1, p0, p1, q0, q1 = c
    if b0 >= 0 and sin2_lo(b0) > (F(1, 9) if MODE == 4 else F(1, 6)): return True
    if p1 < q0 - p1 or q1 - p0 < 360 - q1 or p0 > 180: return True          # order of the gaps
    cg = cos_hi(p0); s2 = sin2_hi(b1)                                       # cos g + sin^2 b (1 - cos g) increases in b, decreases in g
    if cg + s2 * (1 - cg) < 1 - 1 / (2 * r0): return True                   # angle condition for the largest gap
    return MODE == 5 and sin2_lo(b0) >= F(13, 37) ** 2 and unbalanced(c)

def covered(c, L, depth=0):
    global leaves, cut
    L = [b for b in L if all(b[2*i] < c[2*i+1] and b[2*i+1] > c[2*i] for i in range(4))]
    if any(all(b[2*i] <= c[2*i] and b[2*i+1] >= c[2*i+1] for i in range(4)) for b in L): leaves += 1; return True
    if excluded(c): cut += 1; return True
    best = None  # split at a face of a box that crosses the cell; without one, halve the longest side
    for b in L:
        for i in range(4):
            for f in (b[2*i], b[2*i+1]):
                if c[2*i] < f < c[2*i+1]:
                    w = min(f - c[2*i], c[2*i+1] - f) / W[i]
                    if best is None or w > best[0]: best = (w, i, f)
    if best is None:
        i = max(range(4), key=lambda j: (c[2*j+1] - c[2*j]) / W[j])
        if (c[2*i+1] - c[2*i]) / W[i] < F(1, 2000): print('UNCOVERED', [float(x) for x in c]); return False
        best = (0, i, (c[2*i] + c[2*i+1]) / 2)
    _, i, f = best; a = list(c); d = list(c); a[2*i+1] = f; d[2*i] = f
    return covered(tuple(a), L, depth + 1) and covered(tuple(d), L, depth + 1)

if __name__ == '__main__':
    sys.setrecursionlimit(10000); R0, R1, MODE = F(sys.argv[2]), F(sys.argv[3]), int(sys.argv[4]); W = (F(1, 100), F(20), F(20), F(20)); leaves = cut = 0
    B = [tuple(F(x) for x in l.split()[:8]) for l in open(sys.argv[1]) if l.strip() and l[0] != '#']
    # the region lies in this cell: g1 in [120, 180], phi3 = 360 - g3 in [240, 360]
    ok = covered((R0, R1, F(0), F(25), F(120), F(180), F(240), F(360)), B)
    print('mode', MODE, 'r', float(R0), float(R1), 'boxes', len(B), 'cells inside a box', leaves, 'cells outside the region', cut, 'COVERED' if ok else 'NOT COVERED'); sys.exit(0 if ok else 1)
