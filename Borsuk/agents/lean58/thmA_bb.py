#!/usr/bin/env python3
"""lean58 - prototype of the Lean branch-and-bound for Lemma Phi_n (simplex8 Theorem A), same bounds and split rule as
the planned Lean checker.  Usage: thmA_bb.py n [noWI] [eta_num/eta_den]
Box: (t0,t1,d0,d1,s0,s1,e0,e1) rationals; split the widest coordinate (first on ties) at the midpoint.
Box bound (all exact): empty if d1 < (1-t1)/N or A(t0) - 2 d0e < 0 (d0e = max(d0,(1-t1)/N));
W <= Wh = min(W1, WI), W1 = sqrt_up(n (A(t0) - 2 d0e)/4) (k = 30 binary digits), WI = max_k min(k t1, (n-k) d1);
X <= min(s1 Wh, d1 Wh') + min(t1 Wh', e1 Wh); R >= 2 n t0 s0 + 2 t0 + 2 s0 + 2 N (d0e + e0e) - 2;
certified iff 2 N Xhi - Rlo <= -eta."""
import sys, json, time
from fractions import Fraction as Fr
from math import isqrt
n = int(sys.argv[1]); N = n + 1
useWI = 'noWI' not in sys.argv[2:]
eta = Fr(0)
for a in sys.argv[2:]:
    if '/' in a:
        p, q = a.split('/'); eta = Fr(int(p), int(q))
K = 30
def sqrt_up(q):
    if q <= 0: return Fr(0)
    m = (q.numerator << (2 * K)) // q.denominator
    return Fr(isqrt(m) + 1, 1 << K)
def A(t): return (Fr(n + 2) - 2 * t - n * t * t) / N
def wbound(t0, t1, d0, d1):
    if d1 < (1 - t1) / N: return None
    d0e = max(d0, (1 - t1) / N)
    a0 = A(t0) - 2 * d0e
    if a0 < 0: return None
    W = sqrt_up(n * a0 / 4)
    if useWI:
        WI = max(min(k * t1, (n - k) * d1) for k in range(1, n))
        W = min(W, WI)
    return d0e, W
def upper(b):
    t0, t1, d0, d1, s0, s1, e0, e1 = b
    p1 = wbound(t0, t1, d0, d1)
    if p1 is None: return None
    p2 = wbound(s0, s1, e0, e1)
    if p2 is None: return None
    d0e, W = p1; e0e, W2 = p2
    X = min(s1 * W, d1 * W2) + min(t1 * W2, e1 * W)
    R = 2 * n * t0 * s0 + 2 * t0 + 2 * s0 + 2 * N * (d0e + e0e) - 2
    return 2 * N * X - R
st = time.time()
root = (Fr(0), Fr(1)) * 4
stack = [(root, 0)]
S = {'boxes': 0, 'cert': 0, 'empty': 0, 'fail': 0, 'maxdepth': 0}
worst = None
LOC = 'local' in sys.argv[2:]
q4 = Fr(1, 4); rho = Fr(1, 32)
def inloc(b):
    return LOC and all(q4 - rho <= b[2*i] and b[2*i+1] <= q4 + rho for i in range(4))
S['local'] = 0
while stack:
    b, dep = stack.pop(); S['boxes'] += 1; S['maxdepth'] = max(S['maxdepth'], dep)
    if inloc(b): S['local'] += 1; continue
    u = upper(b)
    if u is None: S['empty'] += 1; continue
    if u <= -eta:
        S['cert'] += 1
        if worst is None or u > worst: worst = u
        continue
    if dep >= 60: S['fail'] += 1; continue
    w = [b[2*i+1] - b[2*i] for i in range(4)]
    i = max(range(4), key=lambda j: w[j])
    lo, hi = b[2*i], b[2*i+1]; mid = (lo + hi) / 2
    l = list(b); l[2*i+1] = mid; r = list(b); r[2*i] = mid
    stack.append((tuple(r), dep + 1)); stack.append((tuple(l), dep + 1))
S['sec'] = round(time.time() - st, 1); S['worst'] = float(worst) if worst is not None else None
S['worst_exact'] = str(worst)
print(json.dumps({'n': n, 'WI': useWI, 'eta': str(eta), **S}))

