#!/usr/bin/env python3
"""simplex8 — exact branch and bound for Lemma Phi_n (reduction in notes/reduction.md).
Phi_n(t,d,t',d') = 2N X + 2 - 2n t t' - 2(t+t') - 2N(d+d'),  N = n+1,
X = min(t' W, d W') + min(t W', d' W),  W = min(W1, WI),  W1 = sqrt(n (A(t) - 2d)/4),  WI = max_k min(k t, (n-k) d),
A(t) = (n + 2 - 2t - n t^2)/N, domain D: 0 <= t <= 1, d >= (1-t)/N, 2d <= A(t).
Claim: Phi_n < 0 on D x D (n <= 7), resp. on D x D minus the box |.-1/4|_inf <= rho (n = 8; local part: cert_local8.py).
Upper bound on a box: everything monotone (A decreasing on [0,1]; X increasing in t,d,t',d',W,W'; R increasing).
Exact rationals (dyadic boxes), sqrt rounded up via isqrt.  Usage: cert_phi.py n [rho_inv (n=8: 32)] [maxdepth]"""
import sys, json, time
from fractions import Fraction as Fr
from math import isqrt
n = int(sys.argv[1]); NN = n + 1
rho = Fr(1, int(sys.argv[2])) if len(sys.argv) > 2 and int(sys.argv[2]) > 0 else None
MAXD = int(sys.argv[3]) if len(sys.argv) > 3 else 40
def sqrt_up(q, k=40):
    if q <= 0: return Fr(0)
    m = (q.numerator << (2 * k)) // q.denominator
    return Fr(isqrt(m) + 1, 1 << k)
def A(t): return (Fr(n + 2) - 2 * t - n * t * t) / NN
def point(t0, t1, d0, d1):
    """returns (d0eff, Whi) or None if box x domain empty"""
    if d1 < (1 - t1) / NN: return None
    d0e = max(d0, (1 - t1) / NN)
    a0 = A(t0) - 2 * d0e
    if a0 < 0: return None
    W1 = sqrt_up(n * a0 / 4)
    WI = max(min(k * t1, (n - k) * d1) for k in range(1, n))
    return d0e, min(W1, WI)
q = Fr(1, 4)
def in_local(b):
    if rho is None: return False
    return all(q - rho <= lo and hi <= q + rho for lo, hi in b)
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
stats = {'boxes': 0, 'certified': 0, 'empty': 0, 'local': 0, 'maxdepth': 0, 'fail': 0}
worst = None   # largest certified upper bound (closest to 0)
fails = []
while stack:
    b, dep = stack.pop(); stats['boxes'] += 1; stats['maxdepth'] = max(stats['maxdepth'], dep)
    if in_local(b): stats['local'] += 1; continue
    u = upper(b)
    if u is None: stats['empty'] += 1; continue
    if u < 0:
        stats['certified'] += 1
        if worst is None or u > worst: worst = u
        continue
    if dep >= MAXD:
        stats['fail'] += 1; fails.append([[str(x) for x in iv] for iv in b]); continue
    i = max(range(4), key=lambda j: b[j][1] - b[j][0])
    lo, hi = b[i]; mid = (lo + hi) / 2
    for half in ((lo, mid), (mid, hi)):
        nb = list(b); nb[i] = half; stack.append((tuple(nb), dep + 1))
stats['sec'] = round(time.time() - t_start, 1)
stats['largest_certified_upper_bound'] = float(worst) if worst is not None else None
print(json.dumps({'n': n, 'rho': str(rho), **stats, 'fails(first 5)': fails[:5]}))
sys.exit(0 if stats['fail'] == 0 else 1)   # fail-closed
