#!/usr/bin/env python3
r"""jung8 Lemma H (cross case), exact rational B&B, improved bound (see H.md):
x = lambda in Omega(Delta+) ∩ C_0: transverse |w|^2 <= Qx := A(t) - 2h,  h = max(delta, (1-t)/9);
y = mu in C_0, 8 V-spheres, apex coord mu_+ = (1-u)/9 - p in [-tau, 0):  |w'|^2 <= Qy := min(A(u) - 2v, B2(u,v,p)),
B2 = p^2 + max{|z|^2 : z in [-v,u]^7, sum z = p}.
|lam-mu|^2 - 2 <= (8/9)(t-u)^2 + min(Qx + Qy + 2X, (sqrt Qx + sqrt Qy)^2) - 2,
X = min(u W, h W') + min(t W', max(v,p) W),  W <= min(sqrt(2 Qx), max_k min(k t,(8-k) h)),
W' <= min(sqrt(2 Qy), max_{k=1..7} min(k u, p + (7-k) max(v,0))).
Certify: upper bound < 0 on every box of the domain (t,h,u,v,p).  Exact Fractions; sqrt rounded up.
Geometric domain also has p <= 7u (the 7 non-apex coordinates lie in [-v,u] and sum to p); boxes violating it are
discarded as empty by b2max (relaxed polytope empty).  [code review 2026-12-04: CORRECT on this domain]
Domain note: y may have lambda_0 slightly > 1 (deep points just below H near v_0): u in [0, 33/32] (u <= 1 + 3 sigma/16),
p = -w'_+ may be slightly negative when u > 1; p+ := max(p,0) is the apex negative part.
Usage: cert_H3.py tau_num tau_den [maxdepth]  (sigma = 3 tau / 4; requires tau <= 2/9, i.e. sigma <= 1/6)"""
import sys, json, time
from fractions import Fraction as Fr
from math import isqrt
tau = Fr(int(sys.argv[1]), int(sys.argv[2])); MAXD = int(sys.argv[3]) if len(sys.argv) > 3 else 60
assert 0 < tau <= Fr(2, 9)
UMAX = Fr(33, 32)
def sqrt_up(q, k=40):
    if q <= 0: return Fr(0)
    m = (q.numerator << (2 * k)) // q.denominator
    return Fr(isqrt(m) + 1, 1 << k)
def A(t): return (Fr(10) - 2 * t - 8 * t * t) / 9
ZERO = Fr(0)
def b2max(L, U, p0, p1):
    """max |z|^2 over z in [L,U]^7 with p0 <= sum z <= p1; None if infeasible"""
    if L > U: return None
    best = None
    for k in range(8):
        m = 7 - k; s = k * U + m * L
        if p0 <= s <= p1:
            val = k * U * U + m * L * L
            best = val if best is None else max(best, val)
    for k in range(7):
        m = 6 - k
        for pe in (p0, p1):
            c = pe - k * U - m * L
            if L <= c <= U:
                val = k * U * U + m * L * L + c * c
                best = val if best is None else max(best, val)
    return best
def upper(b):
    (t0, t1), (h0, h1), (u0, u1), (v0, v1), (p0, p1) = b
    # x part
    if h1 < (1 - t1) / 9: return None
    h0e = max(h0, (1 - t1) / 9)
    Qx = A(t0) - 2 * h0e
    if Qx < 0: return None
    # y part
    if p1 < (1 - u1) / 9 or p0 > (1 - u0) / 9 + tau: return None
    p0e = max(p0, (1 - u1) / 9); p1e = min(p1, (1 - u0) / 9 + tau)
    if v1 < -p1e / 7: return None
    v0e = max(v0, -p1e / 7)
    Qs = A(u0) - 2 * v0e
    if Qs < 0: return None
    bm = b2max(-v1, u1, p0e, p1e)
    if bm is None: return None
    Qy = min(Qs, p1e * p1e + bm)
    W = min(sqrt_up(2 * Qx), max(min(k * t1, (8 - k) * h1) for k in range(1, 8)))
    pp = max(p1e, ZERO)                     # upper bound on the apex negative part
    if p0e > 0:                              # apex coordinate negative: positive coords among the other 7
        WI2 = max(min(k * u1, pp + (7 - k) * max(v1, ZERO)) for k in range(1, 8))
    else:                                    # apex may be >= 0: safe count
        WI2 = max(min(k * u1, pp + (8 - k) * max(v1, ZERO)) for k in range(1, 9))
    W2 = min(sqrt_up(2 * Qy), WI2)
    X = min(u1 * W, h1 * W2) + min(t1 * W2, max(v1, pp) * W)
    D2 = max((t1 - u0) ** 2, (u1 - t0) ** 2)
    tri = sqrt_up(Qx) + sqrt_up(Qy)
    return Fr(8, 9) * D2 + min(Qx + Qy + 2 * X, tri * tri) - 2
t_start = time.time()
root = ((Fr(0), Fr(1)), (Fr(0), Fr(1)), (Fr(0), UMAX), (Fr(-1, 7), Fr(1)), ((1 - UMAX) / 9, Fr(1, 9) + tau))
stack = [(root, 0)]
st = {'boxes': 0, 'certified': 0, 'empty': 0, 'fail': 0, 'maxdepth': 0}
worst = None; fails = []
while stack:
    b, dep = stack.pop(); st['boxes'] += 1; st['maxdepth'] = max(st['maxdepth'], dep)
    ub = upper(b)
    if ub is None: st['empty'] += 1; continue
    if ub < 0:
        st['certified'] += 1
        if worst is None or ub > worst: worst = ub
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
