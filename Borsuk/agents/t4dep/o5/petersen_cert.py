"""petersen_cert.py (agent t4dep): EXACT check that SEP-1 colours low5's Petersen set K_c (exact rationals in H = {sum = 0} of Q^5) at
T = 99/100 and 19/20 for c in {5/8, 31/50, 63/100, 49/80}: contacts p_a -> a; z_jk -> the Petersen list assignment (12,13,23 -> 0;
02,03,04 -> 1; 14,34 -> 2; 24 -> 3; 01 -> 4); checks list membership (|z - p_a|^2 < T^2 for its colour a) and that no two points of
one colour are at squared distance >= T^2 (Fractions)."""
import itertools
from fractions import Fraction as Fr
asg = {(1, 2): 0, (1, 3): 0, (2, 3): 0, (0, 2): 1, (0, 3): 1, (0, 4): 1, (1, 4): 2, (3, 4): 2, (2, 4): 3, (0, 1): 4}
d2 = lambda u, v: sum((a - b) ** 2 for a, b in zip(u, v))
for c in (Fr(5, 8), Fr(31, 50), Fr(63, 100), Fr(49, 80)):
    e = lambda i: [Fr(int(t == i)) for t in range(5)]
    P = [[c * (e(a)[t] - Fr(1, 5)) for t in range(5)] for a in range(5)]
    Vp = list(itertools.combinations(range(5), 2)); Z = {jk: [-Fr(1, 2) * (e(jk[0])[t] + e(jk[1])[t] - Fr(2, 5)) for t in range(5)] for jk in Vp}
    for T in (Fr(99, 100), Fr(19, 20)):
        T2 = T * T; pts = [(P[a], a) for a in range(5)] + [(Z[jk], asg[jk]) for jk in Vp]
        ok = all(d2(Z[jk], P[asg[jk]]) < T2 for jk in Vp)                                  # colour allowed by the boundary list
        ok &= all(not (ca == cb and d2(u, v) >= T2) for (u, ca), (v, cb) in itertools.combinations(pts, 2))
        far_contacts = {jk: [a for a in range(5) if d2(Z[jk], P[a]) >= T2] for jk in Vp}
        print('c = %s (r = %s), T = %s: SEP-1 colouring exact check %s; far contacts of z_jk e.g. z_01 -> %s' % (c, Fr(4, 5) * c * c, T, ok, far_contacts[(0, 1)]))
