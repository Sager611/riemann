#!/usr/bin/env python3
r"""jung8 Lemma H, cross case: exact rational B&B for Phi_H < 0 (n = 8, N = 9; Delta+ barycentric coordinates; cell vertex 0).
x: lambda in Omega(Delta+) ∩ C_0 (t, h = max(delta, (1-t)/9)) -- Theorem A(8) variables.
y: mu in C_0 with the 8 V-sphere constraints only, apex coordinate mu_+ in [-tau, 0)
   (t' = u, v = delta'_V = -min of the 7 non-apex transverse coords, p = d_+ = -w'_+ = (1-u)/9 - mu_+).
|lam-mu|^2 <= 2 + Phi_H/9,  Phi_H = 18 X + 2 - 16 t u - 2(t+u) - 18(h + v),
X = min(u W, h W') + min(t W', max(v,p) W),
W <= min(sqrt(8(A(t)-2h)/4), max_k min(k t, (8-k) h)),
W' <= min(sqrt(8(A(u)-2v)/4), max_{k=1..7} min(k u, p + (7-k) max(v,0))),  A(t) = (10 - 2t - 8t^2)/9.
Domain: h >= (1-t)/9, 2h <= A(t);  (1-u)/9 <= p <= (1-u)/9 + tau;  v >= -p/7, 2v <= A(u).
All terms monotone (see jung8/H.md); box upper bound with exact Fractions, sqrt rounded up.
Usage: cert_H.py tau_num tau_den [maxdepth]   (tau = 4 sigma / 3)"""
import sys, json, time
from fractions import Fraction as Fr
from math import isqrt
tau = Fr(int(sys.argv[1]), int(sys.argv[2])); MAXD = int(sys.argv[3]) if len(sys.argv) > 3 else 60
def sqrt_up(q, k=40):
    if q <= 0: return Fr(0)
    m = (q.numerator << (2 * k)) // q.denominator
    return Fr(isqrt(m) + 1, 1 << k)
def A(t): return (Fr(10) - 2 * t - 8 * t * t) / 9
def xpart(t0, t1, h0, h1):
    if h1 < (1 - t1) / 9: return None
    h0e = max(h0, (1 - t1) / 9)
    a0 = A(t0) - 2 * h0e
    if a0 < 0: return None
    W1 = sqrt_up(2 * a0)
    WI = max(min(k * t1, (8 - k) * h1) for k in range(1, 8))
    return h0e, min(W1, WI)
def ypart(u0, u1, v0, v1, p0, p1):
    if p1 < (1 - u1) / 9 or p0 > (1 - u0) / 9 + tau: return None
    if v1 < -p1 / 7: return None
    v0e = max(v0, -p1 / 7)
    a0 = A(u0) - 2 * v0e
    if a0 < 0: return None
    W1 = sqrt_up(2 * a0)
    WI = max(min(k * u1, p1 + (7 - k) * max(v1, Fr(0))) for k in range(1, 8))
    return v0e, min(W1, WI), max(v1, p1)
def upper(b):
    (t0, t1), (h0, h1), (u0, u1), (v0, v1), (p0, p1) = b
    X1 = xpart(t0, t1, h0, h1)
    if X1 is None: return None
    Y1 = ypart(u0, u1, v0, v1, p0, p1)
    if Y1 is None: return None
    h0e, W = X1; v0e, W2, dhi = Y1
    X = min(u1 * W, h1 * W2) + min(t1 * W2, dhi * W)
    R = 16 * t0 * u0 + 2 * t0 + 2 * u0 + 18 * (h0e + v0e) - 2
    return 18 * X - R
t_start = time.time()
root = ((Fr(0), Fr(1)), (Fr(0), Fr(1)), (Fr(0), Fr(1)), (Fr(-1, 7), Fr(1)), (Fr(0), Fr(1, 9) + tau))
stack = [(root, 0)]
st = {'boxes': 0, 'certified': 0, 'empty': 0, 'fail': 0, 'maxdepth': 0}
worst = None; fails = []
while stack:
    b, dep = stack.pop(); st['boxes'] += 1; st['maxdepth'] = max(st['maxdepth'], dep)
    u = upper(b)
    if u is None: st['empty'] += 1; continue
    if u < 0:
        st['certified'] += 1
        if worst is None or u > worst: worst = u
        continue
    if dep >= MAXD:
        st['fail'] += 1; fails.append([[float(x) for x in iv] for iv in b]); continue
    i = max(range(5), key=lambda j: b[j][1] - b[j][0])
    lo, hi = b[i]; mid = (lo + hi) / 2
    for half in ((lo, mid), (mid, hi)):
        nb = list(b); nb[i] = half; stack.append((tuple(nb), dep + 1))
    if st['boxes'] % 200000 == 0:
        print(json.dumps({'progress_boxes': st['boxes'], 'stack': len(stack), 'sec': round(time.time() - t_start)}), flush=True)
st['sec'] = round(time.time() - t_start, 1)
print(json.dumps({'tau': str(tau), 'sigma': str(tau * 3 / 4), **st, 'worst_upper': float(worst) if worst is not None else None, 'fails(first 3)': fails[:3]}))
sys.exit(0 if st['fail'] == 0 else 1)
