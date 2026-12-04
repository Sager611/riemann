#!/usr/bin/env python3
"""jung8: cert_phi.py (simplex8) with a target margin m: certify Phi_n < -m on D_n x D_n (n <= 7).
Same exact rational upper bounds as simplex8/cert_phi.py (copied verbatim), only the acceptance test changes.
Consequence (proof.md Step 5): main-case pairs in C_0 ∩ Omega_n have |x-y|^2 <= 1 - m/(2N);
Step 0 pairs have |x-y|^2 <= 1 - 1/N (see R8.md).  Usage: cert_phi_m.py n m_num m_den [maxdepth]"""
import sys, json, time
from fractions import Fraction as Fr
from math import isqrt
n = int(sys.argv[1]); NN = n + 1
target = Fr(int(sys.argv[2]), int(sys.argv[3]))
MAXD = int(sys.argv[4]) if len(sys.argv) > 4 else 40
def sqrt_up(q, k=40):
    if q <= 0: return Fr(0)
    m = (q.numerator << (2 * k)) // q.denominator
    return Fr(isqrt(m) + 1, 1 << k)
def A(t): return (Fr(n + 2) - 2 * t - n * t * t) / NN
def point(t0, t1, d0, d1):
    if d1 < (1 - t1) / NN: return None
    d0e = max(d0, (1 - t1) / NN)
    a0 = A(t0) - 2 * d0e
    if a0 < 0: return None
    W1 = sqrt_up(n * a0 / 4)
    WI = max(min(k * t1, (n - k) * d1) for k in range(1, n))
    return d0e, min(W1, WI)
def upper(b):
    (t0, t1), (d0, d1), (s0, s1), (e0, e1) = b
    p1 = point(t0, t1, d0, d1)
    if p1 is None: return None
    p2 = point(s0, s1, e0, e1)
    if p2 is None: return None
    d0e, W = p1; e0e, W2 = p2
    X = min(s1 * W, d1 * W2) + min(t1 * W2, e1 * W)
    R = 2 * n * t0 * s0 + 2 * t0 + 2 * s0 + 2 * NN * (d0e + e0e) - 2
    return 2 * NN * X - R
t_start = time.time()
root = ((Fr(0), Fr(1)), (Fr(0), Fr(1)), (Fr(0), Fr(1)), (Fr(0), Fr(1)))
stack = [(root, 0)]
st = {'boxes': 0, 'certified': 0, 'empty': 0, 'fail': 0, 'maxdepth': 0}
worst = None
while stack:
    b, dep = stack.pop(); st['boxes'] += 1; st['maxdepth'] = max(st['maxdepth'], dep)
    u = upper(b)
    if u is None: st['empty'] += 1; continue
    if u < -target:
        st['certified'] += 1
        if worst is None or u > worst: worst = u
        continue
    if dep >= MAXD: st['fail'] += 1; continue
    i = max(range(4), key=lambda j: b[j][1] - b[j][0])
    lo, hi = b[i]; mid = (lo + hi) / 2
    for half in ((lo, mid), (mid, hi)):
        nb = list(b); nb[i] = half; stack.append((tuple(nb), dep + 1))
st['sec'] = round(time.time() - t_start, 1)
print(json.dumps({'n': n, 'target_m': str(target), **st, 'worst_upper': float(worst) if worst is not None else None}))
sys.exit(0 if st['fail'] == 0 else 1)
