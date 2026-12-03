#!/usr/bin/env python3
"""crit5: Borsuk-graph-of-S^2 family inside the Open5 domain (r = 5/16 < 1/3).
S = {(u/2, 1/4) : u in S^2 subset R^3} lies on the circumsphere |x|^2 = 5/16 (radius-1/2 two-sphere, centre offset 1/4).
2N rational unit vectors (inverse stereographic images of rationals near a Fibonacci set, exact antipodes) plus one hub
q = (P, -h) on the sphere below with 2r + 2(1/4)h + |P| < 1 (so |x - q| < 1 for every x in S; possible because r < 1/3).
Contacts: q and four sample points whose tetrahedron contains -2 P (1/4)/h. Far pairs on S: angle > 2 arcsin T.
Usage: build_s2.py N out.json [seed]"""
import json, math, sys, random
from fractions import Fraction as F

def rat_unit(u, den):
    # exact rational unit vector near u (projection from the pole opposite to u3 sign)
    sgn = 1 if u[2] <= 0 else -1  # project from (0,0,-sgn)... choose pole far from u
    pole = -sgn
    s = F(u[0] / (1 - pole * u[2])).limit_denominator(den)
    t = F(u[1] / (1 - pole * u[2])).limit_denominator(den)
    d = s * s + t * t + 1
    v = [2 * s / d, 2 * t / d, pole * (s * s + t * t - 1) / d]
    assert sum(x * x for x in v) == 1
    return v

def to_sphere(q0, target, r, den):
    d = [F(target[i] - float(q0[i])).limit_denominator(den) for i in range(4)]
    dd = sum(x * x for x in d)
    s = -2 * sum(q0[i] * d[i] for i in range(4)) / dd
    p = [q0[i] + s * d[i] for i in range(4)]
    assert sum(x * x for x in p) == r
    return p

def main():
    N, out = int(sys.argv[1]), sys.argv[2]
    rng = random.Random(int(sys.argv[3]) if len(sys.argv) > 3 else 1)
    r = F(5, 16); zeta = F(1, 4)
    # Fibonacci directions in the hemisphere z > 0 (slightly rotated, generic), N of them; antipodes added
    U = []
    ga = math.pi * (3 - math.sqrt(5))
    rot = [rng.uniform(-0.3, 0.3) for _ in range(3)]
    pts = []
    for i in range(2 * N):
        z = 1 - (i + 0.5) / N
        rr = math.sqrt(max(0.0, 1 - z * z)); th = ga * i
        pts.append((rr * math.cos(th), rr * math.sin(th), z))
    # keep one of each near-antipodal pair: the first N (z > 0 roughly), generic small rotation
    def R(v):
        a, b, c = rot
        x, y, z = v
        y, z = y * math.cos(a) - z * math.sin(a), y * math.sin(a) + z * math.cos(a)
        x, z = x * math.cos(b) + z * math.sin(b), -x * math.sin(b) + z * math.cos(b)
        x, y = x * math.cos(c) - y * math.sin(c), x * math.sin(c) + y * math.cos(c)
        return (x, y, z)
    half = [rat_unit(R(p), 10 ** 4) for p in pts[:N]]
    allu = half + [[-x for x in u] for u in half]
    X = [[u[0] / 2, u[1] / 2, u[2] / 2, zeta] for u in allu]
    # hub q: h = 0.555, |P| ~ 0.067, generic direction
    h = 0.555; pn = math.sqrt(float(r) - h * h)
    pd = [0.3, -0.5, 0.81]; nn = math.sqrt(sum(x * x for x in pd)); pd = [x / nn for x in pd]
    q = to_sphere([F(1, 2), F(0), F(0), F(-1, 4)], [pn * pd[0], pn * pd[1], pn * pd[2], -h], r, 10 ** 9)
    Pq = q[:3]; hq = -q[3]
    check = 2 * r + 2 * zeta * hq
    assert hq > 0 and check < 1 and sum(x * x for x in Pq) < (1 - check) ** 2, "hub not within 1 of all of S"
    # contacts: four sample points whose tetrahedron contains g = -2 P zeta / h (choose near-regular tetrahedron)
    g = [-2 * x * zeta / hq for x in Pq]
    tet = [(1, 1, 1), (1, -1, -1), (-1, 1, -1), (-1, -1, 1)]
    idx = []
    for t in tet:
        tn = [x / math.sqrt(3) for x in t]
        best = max(range(len(allu)), key=lambda i: sum(float(allu[i][k]) * tn[k] for k in range(3)))
        idx.append(best)
    pts4 = X + [q]
    contacts = idx + [len(X)]
    # barycentric weights exactly
    A = [[pts4[c][i] for c in contacts] + [F(0)] for i in range(4)] + [[F(1)] * 5 + [F(1)]]
    for col in range(5):
        piv = next(i for i in range(col, 5) if A[i][col] != 0)
        A[col], A[piv] = A[piv], A[col]
        for i in range(5):
            if i != col and A[i][col] != 0:
                f = A[i][col] / A[col][col]
                A[i] = [A[i][j] - f * A[col][j] for j in range(6)]
    lam = [A[i][5] / A[i][i] for i in range(5)]
    print("contacts", contacts, "lambda", [round(float(x), 4) for x in lam])
    assert all(x > 0 for x in lam)
    json.dump({"r": str(r), "T": "19/20", "contacts": contacts, "lambda": [str(x) for x in lam],
               "points": [[str(x) for x in p] for p in pts4], "note": "crit5 S^2 Borsuk family, hub last"}, open(out, "w"))
    print("n", len(pts4))

if __name__ == "__main__":
    main()
