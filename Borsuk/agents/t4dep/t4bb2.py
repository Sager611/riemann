"""t4bb2.py (agent t4dep): t4bb.py over a RANGE of regular configurations: box dimension 0 is a ∈ [a_lo, a_hi] (contacts a·s_i,
r = 3a²); a witness must work for every a of the box (Omega(a) ∩ ... via |x|² <= 3a_lo², |x - a s_i|² <= 1 at a_lo and a_hi
(convex in a), cylinder constraints a <x, s_i - s_j> > w_j - w_i at both a endpoints (linear in a)).
Original description: EXACT barrier for the literal T4 family at the regular configuration q_i = a(±1,±1,±1,0), r = 3a²:
rules = cap {x4 <= C} + cylinders {x4 >= C, <x, q_i> + w_i >= <x, q_j> + w_j} (cap depth C, power shifts w, frame x4 <= 1/2).
Claim: for every (C, w) some part contains two points at distance >= 1 (hence, by convexity, a pair at distance exactly 1 strictly
inside the part: K = that pair + the contacts defeats the rule).  Symmetry (S4 permutes the contacts): w_0 = max = 0 >= w_1 >= w_2 >= w_3.
Branch and bound over boxes of (C, w_1, w_2, w_3); a box is closed by a WITNESS: part k and exact rational x, y in Omega with
|x - y|² >= 1 that lie STRICTLY inside part k for every parameter of the box (robust part: worst-case offsets).
Output JSON for t4bb2_check.py.  Usage: t4bb2.py a_lo_num a_lo_den a_hi_num a_hi_den OUT.json [MAXBOX]"""
import sys, os, json, time
import numpy as np
from fractions import Fraction as Fr
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from t4dlib import omega_parts, starts, maxdist, Body

aL = Fr(int(sys.argv[1]), int(sys.argv[2])); aH = Fr(int(sys.argv[3]), int(sys.argv[4])); OUT = sys.argv[5]
MAXBOX = int(sys.argv[6]) if len(sys.argv) > 6 else 200000; INF = float('inf')
SG = [(1, 1, 1), (1, -1, -1), (-1, 1, -1), (-1, -1, 1)]
Sv = [tuple(Fr(s) for s in sg) + (Fr(0),) for sg in SG]; Sf = np.array([[float(s) for s in sg] + [0.0] for sg in SG])
U = starts(48, 7); EPS = 1e-9
A0 = np.array([[0, 0, 0, 1.0]]); b0 = np.array([0.5]); Rf = (3 * float(aH) ** 2) ** 0.5


def robust(k, box):
    """(centers, r2, A, b) of the robust part k for the box (A x <= b); None if empty by definition."""
    (a0, a1) = box[0]; C0, C1 = box[1]; w = [(0.0, 0.0)] + list(box[2:])
    cen = np.vstack([np.zeros(4)] + [a0 * Sf[i] for i in range(4)] + [a1 * Sf[i] for i in range(4)])
    r2 = np.r_[3 * a0 * a0, np.ones(8)]
    A = [A0[0]]; b = [b0[0]]
    if k == 0:
        if C0 == -INF: return None
        A.append([0, 0, 0, 1.0]); b.append(C0 - EPS)
    else:
        i = k - 1
        if C1 == INF: return None
        A.append([0, 0, 0, -1.0]); b.append(-(C1 + EPS))
        for j in range(4):
            if j == i: continue
            rhs = w[j][1] - w[i][0]
            if rhs == INF: return None
            for aa in (a0, a1):
                A.append(-aa * (Sf[i] - Sf[j])); b.append(-(rhs + EPS))
    return cen, r2, np.array(A, float), np.array(b, float)


def in_omega_exact(p, box):
    a0, a1 = Fr(box[0][0]), Fr(box[0][1])
    if sum(x * x for x in p) > 3 * a0 * a0: return False
    for aa in (a0, a1):
        for s in Sv:
            if sum((x - aa * y) ** 2 for x, y in zip(p, s)) > 1: return False
    return p[3] <= Fr(1, 2)


def strict_exact(k, box, p):
    """p strictly inside part k for every parameter of the box (exact; a enters linearly: both endpoints)."""
    a0, a1 = Fr(box[0][0]), Fr(box[0][1]); C0, C1 = box[1]; w = [(0.0, 0.0)] + list(box[2:])
    if k == 0: return C0 != -INF and p[3] < Fr(C0)
    i = k - 1
    if C1 == INF or not p[3] > Fr(C1): return False
    for j in range(4):
        if j == i: continue
        L = sum(x * (y - z) for x, y, z in zip(p, Sv[i], Sv[j]))
        if w[j][1] == INF or w[i][0] == -INF: return False
        rhs = Fr(w[j][1]) - Fr(w[i][0])
        if not (a0 * L > rhs and a1 * L > rhs): return False
    return True


def rat(z): return tuple(Fr(int(round(v * 2 ** 34)), 2 ** 34) for v in z)


def witness(box):
    for k in range(5):
        H = robust(k, box)
        if H is None: continue
        B = Body(H[0], H[1], H[2], H[3]); s, xin = B.interior()
        if not (s > 1e-10): continue
        bst, rows = maxdist(B, B, U, maxit=150)
        if rows is None or bst < 1 + 1e-8: continue
        for row in rows[np.argsort(-np.nan_to_num(rows[:, 0], nan=-1))][:6]:
            if not (np.isfinite(row[0]) and row[0] >= 1 + 1e-8): continue
            x, y = row[5:9], row[9:13]
            for t in (1e-9, 1e-8, 1e-7, 1e-6, 1e-5, 1e-4):
                px = rat(x + t * (xin - x)); py = rat(y + t * (xin - y))
                if (in_omega_exact(px, box) and in_omega_exact(py, box) and strict_exact(k, box, px) and strict_exact(k, box, py)
                        and sum((u - v) ** 2 for u, v in zip(px, py)) >= 1):
                    return k, px, py
    return None


def sorted_possible(box):
    """box meets {0 >= w1 >= w2 >= w3}"""
    (l1, h1), (l2, h2), (l3, h3) = box[2:]
    return h1 >= l2 and h2 >= l3 and l1 <= 0


M = 0.6
roots = []
for Cint in ((-INF, -0.6), (-0.6, 0.5), (0.5, INF)):
    for w1 in ((-INF, -M), (-M, 0.0)):
        for w2 in ((-INF, -M), (-M, 0.0)):
            for w3 in ((-INF, -M), (-M, 0.0)):
                roots.append([[float(aL), float(aH)], Cint, w1, w2, w3])
sys.setrecursionlimit(10000)
cnt = {'boxes': 0, 'leaves': 0, 'skipped': 0, 'fails': 0}; t0 = time.time()


def solve(box, depth):
    cnt['boxes'] += 1
    if cnt['boxes'] % 2000 == 0: print('boxes', cnt['boxes'], 'leaves', cnt['leaves'], round(time.time() - t0, 1), 's', flush=True)
    if not sorted_possible(box):
        cnt['skipped'] += 1; return {'box': box, 'skip': 'unsorted'}
    wv = witness(box)
    if wv is not None:
        cnt['leaves'] += 1; k, px, py = wv
        return {'box': box, 'part': k, 'x': [str(v) for v in px], 'y': [str(v) for v in py]}
    widths = [(hi - lo) if np.isfinite(lo) and np.isfinite(hi) else -1 for lo, hi in box]
    d = int(np.argmax(widths))
    if widths[d] < 1e-6 or cnt['boxes'] > MAXBOX:
        cnt['fails'] += 1; return {'box': box, 'fail': 1}
    lo, hi = box[d]; mid = 0.5 * (lo + hi)
    b1 = [list(x) for x in box]; b2 = [list(x) for x in box]; b1[d] = [lo, mid]; b2[d] = [mid, hi]
    return {'box': box, 'split': d, 'mid': mid, 'children': [solve(b1, depth + 1), solve(b2, depth + 1)]}


tree = [solve(b, 0) for b in roots]
print('a in [%s, %s]' % (aL, aH), 'boxes', cnt['boxes'], 'leaves', cnt['leaves'], 'skipped(unsorted)', cnt['skipped'], 'fails', cnt['fails'],
      round(time.time() - t0, 1), 's', flush=True)
json.dump({'aL': [aL.numerator, aL.denominator], 'aH': [aH.numerator, aH.denominator], 'M': M, 'roots': tree, 'complete': cnt['fails'] == 0}, open(OUT, 'w'))
