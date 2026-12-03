#!/usr/bin/env python3
"""crit5: exact checks of the fixed hub contacts p4, p5 used in the proof of Theorem NR (NOTE.md section 2).
Reads certs/x_T099_M36.json (indices 72, 73). All checks exact (Fraction); explicit checks survive python -O.
"""
import json, sys
from fractions import Fraction as F

def check(c, msg):
    if not c:
        print("FAIL:", msg); sys.exit(2)
    print("ok  ", msg)

d = json.load(open(sys.argv[1] if len(sys.argv) > 1 else "certs/x_T099_M36.json"))
r = F(d["r"]); check(r == F(17, 50), "r = 17/50")
P = [[F(s) for s in p] for p in d["points"]]
p4, p5 = P[72], P[73]
for name, p in (("p4", p4), ("p5", p5)):
    check(sum(x * x for x in p) == r, name + " on the sphere |p|^2 = r")
    h = -p[3]; rho2 = p[0] ** 2 + p[1] ** 2
    check(h > 0, name + ": z = -h < 0")
    bound = F(8, 25) - F(3, 5) * h
    check(bound > 0 and rho2 < bound * bound, name + ": rho < 8/25 - (3/5) h, so |x - " + name + "| < 1 for EVERY x on C")
check(p4[2] > 0 > p5[2], "w4 > 0 > w5")
check(sum((a - b) ** 2 for a, b in zip(p4, p5)) < 1, "|p4 - p5| < 1")
V = (p5[2] * p4[0] - p4[2] * p5[0], p5[2] * p4[1] - p4[2] * p5[1])
check(V != (0, 0), "V = w5 P4 - w4 P5 != 0 (det[x, -x, p4, p5] = 0 only for (a,b) parallel to V)")
check(V[1] != 0, "V not parallel to (1, 0): the antipodal pair +-p1 passes")
# p1 = (1/2, 0, 0, 3/10) not in span(p4, p5): span(p4,p5) with w = 0 is the line of q = w5 p4 - w4 p5
q = [p5[2] * a - p4[2] * b for a, b in zip(p4, p5)]
check(q[2] == 0 and q[3] != 0, "span(p4,p5) meets {w=0} in the line R q, q has z != 0")
p1 = [F(1, 2), F(0), F(0), F(3, 10)]
t = p1[3] / q[3]
check([t * x for x in q] != p1, "p1 not in span(p4, p5)")
# barycentric point U / beta must lie in the disk of radius (sqrt6 - sqrt2)/8 > 0.129 around 0
kappa = p4[2] / (-p5[2])
U = (-(p4[0] + kappa * p5[0]), -(p4[1] + kappa * p5[1]))
beta = (-p4[3] + kappa * (-p5[3])) / F(3, 10)
check(kappa > 0 and beta > 0, "kappa = w4/|w5| > 0, beta = (h4 + kappa h5)/(3/10) > 0")
u2 = (U[0] ** 2 + U[1] ** 2) / beta ** 2
check(u2 < F(129, 1000) ** 2, "|U/beta| < 0.129 <= (sqrt6 - sqrt2)/8: lambda > 0 for p1, p2, p3 within 15 deg of 0, 120, 240 deg")
# sqrt6 - sqrt2 > 1.032 via rational squares: sqrt6 > 2.449 (2.449^2 < 6), sqrt2 < 1.4143 (1.4143^2 > 2)
check(F(2449, 1000) ** 2 < 6 and F(14143, 10000) ** 2 > 2 and F(2449, 1000) - F(14143, 10000) > F(1032, 1000), "(sqrt6 - sqrt2)/8 > 0.129")
# affine independence of p1, p2, p3 (nondegenerate triangle in the plane) and p4, p5: (w, z)-minor of p4 - p1, p5 - p1
m = p4[2] * (p5[3] - F(3, 10)) - p5[2] * (p4[3] - F(3, 10))
check(m != 0, "(w,z)-minor of (p4 - p1, p5 - p1) nonzero: p1..p5 affinely independent for any nondegenerate p1 p2 p3 on C")
# fixed configuration c* = (17/50; p1, p2, p3, p4, p5) with p1 = c(1,0), p2, p3 = points 24, 48 (rational points of C)
p2, p3 = P[24], P[48]
for name, p in (("p2", p2), ("p3", p3)):
    check(p[2] == 0 and p[3] == F(3, 10) and (2 * p[0]) ** 2 + (2 * p[1]) ** 2 == 1, name + " is a rational point of C")
check(P[0] == p1, "p1 = c(1,0) is point 0")
def det4(rows):
    # exact 4x4 determinant (Laplace along the first row)
    def det3(m):
        return (m[0][0] * (m[1][1] * m[2][2] - m[1][2] * m[2][1]) - m[0][1] * (m[1][0] * m[2][2] - m[1][2] * m[2][0])
                + m[0][2] * (m[1][0] * m[2][1] - m[1][1] * m[2][0]))
    tot = F(0)
    for j in range(4):
        minor = [[rows[i][k] for k in range(4) if k != j] for i in range(1, 4)]
        tot += (-1) ** j * rows[0][j] * det3(minor)
    return tot
pm1 = [F(-1, 2), F(0), F(0), F(3, 10)]
F0 = {"p1": p1, "-p1 (antipode c(-1,0))": pm1, "p2": p2, "p3": p3}
names = list(F0)
for i in range(len(names)):
    x = F0[names[i]]
    t = x[3] / q[3]
    check([t * c for c in q] != x, names[i] + " not in span(p4, p5) (so H_x is a hyperplane)")
    for j in range(i + 1, len(names)):
        check(det4([x, F0[names[j]], p4, p5]) != 0, "det[" + names[i] + ", " + names[j] + ", p4, p5] != 0")
# exact barycentric weights of the fixed contacts
C5 = [p1, p2, p3, p4, p5]
m5 = [[C5[c][i] for c in range(5)] + [F(0)] for i in range(4)] + [[F(1)] * 5 + [F(1)]]
for col in range(5):
    piv = next((i for i in range(col, 5) if m5[i][col] != 0), None)
    check(piv is not None, "contacts affinely independent (pivot in column %d)" % col)
    m5[col], m5[piv] = m5[piv], m5[col]
    for i in range(5):
        if i != col and m5[i][col] != 0:
            f = m5[i][col] / m5[col][col]
            m5[i] = [m5[i][j] - f * m5[col][j] for j in range(6)]
lam = [m5[i][5] / m5[i][i] for i in range(5)]
check(all(x > 0 for x in lam) and sum(lam) == 1, "ContactRep 5 of c*: lambda > 0, sum 1 (exact)")
print("ALL GENERAL CHECKS PASSED; |U/beta| =", float(u2) ** 0.5, " kappa =", float(kappa), " lambda =", [round(float(x), 4) for x in lam])


