#!/usr/bin/env python3
"""crit5: exact checks for the dilation step of Theorem K (NOTE.md Answer 3, section 6). Fails closed (exit 2).
b0333_610 dilated about o = 0 by s = 1000002/10^6: s^2 max d^2 < 1 (diam <= 1), s^2 R^2 in (0.3042, r_B) and < 3/8 (same row,
same contacts and weights, no new sphere points), and (992008/10^6)^2 < s^2 H where [L, H) is the exact validity interval of the
T0 = 992/1000 certificate (recomputed here from the certificate, as in tinterval.py)."""
import json, sys
from fractions import Fraction as F
def check(c, msg):
    print(("ok   " if c else "FAIL ") + msg)
    if not c:
        sys.exit(2)
D = json.load(open("certs/b0333_610_full.json"))
P = [[F(t) for t in p] for p in D["points"]]; n = len(P)
mx = max(sum((P[i][k] - P[j][k]) ** 2 for k in range(4)) for i in range(n) for j in range(i + 1, n))
s = F(1000002, 10 ** 6); r = F(D["r"]); rB = F(3256431, 8695552)
check(all(sum(x * x for x in p) <= r for p in P), "all points in the closed ball of squared radius r (centre o = 0)")
check(s * s * mx < 1, "s^2 * max d^2 < 1 (max d^2 = %.10f)" % float(mx))
check(F(3042, 10000) < s * s * r < rB and s * s * r < F(3, 8) and s * s * r >= F(3, 10), "s^2 r in (0.3042, r_B), in [3/10, 3/8)")
C = json.load(open("certs/klock_b0333_992.json")); Y = C["indices"]; T2 = F(C["T"]) ** 2
Q = json.load(open("certs/b0333_full_992.json"))["points"]
check(Q == D["points"], "b0333_full_992.json has the same points as b0333_610_full.json")
d2 = sorted({sum((P[x][k] - P[y][k]) ** 2 for k in range(4)) for i, x in enumerate(Y) for y in Y[i + 1:]})
H = min(x for x in d2 if x > T2)
check(F(992008, 10 ** 6) ** 2 < s * s * H, "(992008/10^6)^2 < s^2 H, H = smallest squared distance of Y above (992/1000)^2")
print("DILATION CHECKS PASSED")
