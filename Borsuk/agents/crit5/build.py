#!/usr/bin/env python3
"""crit5: build an exact admissible five-contact set whose far graph has no local reducible configuration.

Construction (r = 17/50, centre o = 0, coordinates (u, v, w, z)):
  circle C = {(a/2, b/2, 0, 3/10) : a^2 + b^2 = 1}  (radius 1/2, lies ON the circumsphere |x|^2 = 17/50);
  2M rational points of C near angles k*pi/M (antipodal pairs exact), three of them (k = 0, 2M/3, 4M/3) are contacts;
  two more contacts p4, p5 on the sphere below (z < 0), w4 > 0 > w5, small in-plane offsets in opposite directions,
  each far (> T) from an arc of C of about 200 degrees.
Usage: build.py T_num T_den M out.json [g4 g5 fac4 fac5]   (defaults 0.2 0.25 0.75 0.6; use 0.6 0.5 0.8 0.8 for T = 0.9)
"""
import json, math, sys
from fractions import Fraction as F

def rat_circle(theta, den):
    # rational point on the unit circle near angle theta in [0, pi)
    t = F(math.tan(theta / 2)).limit_denominator(den)
    return ((1 - t * t) / (1 + t * t), 2 * t / (1 + t * t))

def to_sphere(q0, target, r, den):
    # second intersection of the line q0 + s d (d ~ target - q0, rational) with |x|^2 = r; q0 rational on the sphere
    d = [F(target[i] - float(q0[i])).limit_denominator(den) for i in range(4)]
    dd = sum(x * x for x in d)
    s = -2 * sum(q0[i] * d[i] for i in range(4)) / dd
    p = [q0[i] + s * d[i] for i in range(4)]
    assert sum(x * x for x in p) == r
    return p

def main():
    Tn, Td, M, out = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), sys.argv[4]
    T = F(Tn, Td); T2 = T * T
    r = F(17, 50); zeta = F(3, 10)
    assert M % 3 == 0
    pts = []
    half = []
    for k in range(M):
        a, b = rat_circle(k * math.pi / M, 10 ** 6)
        half.append((a, b))
    circ = half + [(-a, -b) for (a, b) in half]
    for (a, b) in circ:
        assert a * a + b * b == 1
        pts.append([a / 2, b / 2, F(0), zeta])
    # p4, p5 targets: |x - p|^2 = 2r + 2 zeta h - rho cos(theta - psi); far iff cos(theta - psi) < gamma
    Tf = float(T2)
    g4, g5, f4, f5 = (0.2, 0.25, 0.75, 0.6) if len(sys.argv) <= 5 else tuple(float(x) for x in sys.argv[5:9])
    rho4 = f4 * (1 - Tf) / (1 + g4)
    rho5 = f5 * (1 - Tf) / (1 + g5)
    psi4 = math.radians(92.5 + 180.0 / M / 7)  # off the grid directions (mod 180 deg)
    h4 = (Tf - 2 * float(r) + g4 * rho4) / (2 * float(zeta))
    h5 = (Tf - 2 * float(r) + g5 * rho5) / (2 * float(zeta))
    w4 = math.sqrt(float(r) - h4 * h4 - rho4 * rho4)
    w5 = -math.sqrt(float(r) - h5 * h5 - rho5 * rho5)
    t4 = [rho4 * math.cos(psi4), rho4 * math.sin(psi4), w4, -h4]
    t5 = [-rho5 * math.cos(psi4), -rho5 * math.sin(psi4), w5, -h5]
    p4 = to_sphere([F(0), F(0), F(3, 10), F(-1, 2)], t4, r, 10 ** 9)
    p5 = to_sphere([F(0), F(0), F(-3, 10), F(-1, 2)], t5, r, 10 ** 9)
    pts.append(p4); pts.append(p5)
    n = len(pts)
    contacts = [0, 2 * M // 3, 4 * M // 3, n - 2, n - 1]
    # barycentric weights: sum lam p = 0, sum lam = 1 (5x5 exact solve)
    A = [[pts[c][i] for c in contacts] for i in range(4)] + [[F(1)] * 5]
    rhs = [F(0)] * 4 + [F(1)]
    m = [row[:] + [rhs[i]] for i, row in enumerate(A)]
    for col in range(5):
        piv = next(i for i in range(col, 5) if m[i][col] != 0)
        m[col], m[piv] = m[piv], m[col]
        for i in range(5):
            if i != col and m[i][col] != 0:
                f = m[i][col] / m[col][col]
                m[i] = [m[i][j] - f * m[col][j] for j in range(6)]
    lam = [m[i][5] / m[i][i] for i in range(5)]
    data = {"r": str(r), "T": str(T), "M": M, "contacts": contacts, "lambda": [str(x) for x in lam],
            "points": [[str(x) for x in p] for p in pts],
            "note": "crit5 circle construction; all points on the sphere |x|^2 = r; o = 0"}
    with open(out, "w") as fh:
        json.dump(data, fh, indent=0)
    print("n", n, "lambda", [float(x) for x in lam])
    print("p4", [float(x) for x in p4], "p5", [float(x) for x in p5])

if __name__ == "__main__":
    main()


