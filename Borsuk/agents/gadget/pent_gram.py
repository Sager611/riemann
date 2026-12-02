#!/usr/bin/env python3
"""pent_gram.py — rational Gram matrices of Reuleaux pentagrams on the S^2 link of a unit K_m (radius^2 rho2 = (m+1)/(2m),
edge inner product sig = rho2 - 1/2 = 1/(2m)).  Basis c0, c1, c2 with Gram G3 = [[r, x01, s], [x01, r, x12], [s, x12, r]];
c3: <c3,c0> = s, <c3,c1> = s, <c3,c2> = x23 (solve |c3|^2 = r: quadratic in x23); c4: <c4,c0> = x40, <c4,c1> = s,
<c4,c2> = s (quadratic in x40).  Requires both discriminants to be rational squares.  Non-edges must have inner product
> s (distance < 1).  Prints solutions as fractions.
Usage: pent_gram.py m maxden [maxsol]"""
import sys, json, math
from fractions import Fraction as Fr
m = int(sys.argv[1]); MAXD = int(sys.argv[2]); MAXS = int(sys.argv[3]) if len(sys.argv) > 3 else 10
r = Fr(m + 1, 2 * m); s = Fr(1, 2 * m)

def inv3(G):
    a, b, c = G[0]; d, e, f = G[1]; g, h, i = G[2]
    det = a * (e * i - f * h) - b * (d * i - f * g) + c * (d * h - e * g)
    if det == 0: return None, det
    adj = [[e * i - f * h, c * h - b * i, b * f - c * e], [f * g - d * i, a * i - c * g, c * d - a * f], [d * h - e * g, b * g - a * h, a * e - b * d]]
    return [[adj[x][y] / det for y in range(3)] for x in range(3)], det

def qf(v, M, w):
    return sum(v[x] * M[x][y] * w[y] for x in range(3) for y in range(3))

def isqrt_fr(q):
    if q < 0: return None
    n, d = q.numerator, q.denominator
    a = math.isqrt(n); b = math.isqrt(d)
    if a * a == n and b * b == d: return Fr(a, b)
    return None

def roots(M, fixed_pos, other):
    # v = vector with unknown x at index fixed_pos, others given; solve v^T M v = r
    # v = u + x e  -> (e^T M e) x^2 + 2 (u^T M e) x + u^T M u - r = 0
    u = list(other); u[fixed_pos] = Fr(0)
    e = [Fr(0)] * 3; e[fixed_pos] = Fr(1)
    A = qf(e, M, e); B = 2 * qf(u, M, e); C = qf(u, M, u) - r
    D = B * B - 4 * A * C
    sq = isqrt_fr(D)
    if sq is None: return []
    return [(-B + sq) / (2 * A), (-B - sq) / (2 * A)]

sols = []
cands = sorted({Fr(p, q) for q in range(1, MAXD + 1) for p in range(0, 2 * q * q) if s < Fr(p, q) < r})
for x01 in cands:
    for x12 in cands:
        G3 = [[r, x01, s], [x01, r, x12], [s, x12, r]]
        M, det = inv3(G3)
        if M is None or det <= 0: continue
        # positive definite: leading minors
        if r * r - x01 * x01 <= 0: continue
        for x23 in roots(M, 2, [s, s, Fr(0)]):
            if not (s < x23 < r): continue
            for x40 in roots(M, 0, [Fr(0), s, s]):
                if not (s < x40 < r): continue
                v3 = [s, s, x23]; v4 = [x40, s, s]
                x34 = qf(v3, M, v4)
                if not (s < x34 < r): continue
                sols.append({'x01': str(x01), 'x12': str(x12), 'x23': str(x23), 'x34': str(x34), 'x40': str(x40)})
                if len(sols) >= MAXS: break
            if len(sols) >= MAXS: break
        if len(sols) >= MAXS: break
    if len(sols) >= MAXS: break
print(json.dumps({'m': m, 'rho2': str(r), 'sig': str(s), 'maxden': MAXD, 'n': len(sols), 'solutions': sols}))
