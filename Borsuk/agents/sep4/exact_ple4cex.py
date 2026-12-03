"""exact_ple4cex.py (agent sep4): EXACT version of the PLE4 counterexample found by the pool CEGAR at the regular configuration
r = 0.32 (aws/pleadv_reg_0.3200_cex.npy).  Contacts replaced by rational points on the sphere |q|^2 = 8/25 (inverse stereographic
projection from (2/5, 2/5, 0)), within 1e-10 of the float contacts; other points rounded to denominator 10^12.  All checks in exact
rational arithmetic (fractions.Fraction):
 (1) Open4 regime: |q_a|^2 = 8/25, 0 = sum lam_a q_a with lam_a > 0 (exact), q affinely independent; every other point strictly inside
     the ball, within 1 of every contact; all pairwise squared distances <= 1;
 (2) PLE4(T = 99/100, beta = BETA): beta^2 > r - T^2/4 (caps independent); slab points |x_4| <= beta, cap points |x_4| > beta;
     nearest-contact cells with exact strict margins;
 (3) the obstruction: two cap points y-, y+ in opposite caps, |y- - y+|^2 >= T^2, and for each of y-, y+ the slab points at squared
     distance >= T^2 cover all four cells -> both have PLE4 list {4} and are adjacent: PLE4 cannot colour the set;
 (4) for contrast: an explicit SEP4-1 colouring of the same set at T (contacts 0..3), checked exactly.
Usage: exact_ple4cex.py CEX.npy OUT.json"""
import sys, json
from fractions import Fraction as F
import numpy as np
sys.path.insert(0, __import__('os').path.dirname(__import__('os').path.abspath(__file__)))
import sep4lib as S
Xf = np.load(sys.argv[1]); OUT = sys.argv[2]
R2 = F(8, 25); T2 = F(9801, 10000); BETA = F(27392, 100000)
s0 = [F(2, 5), F(2, 5), F(0)]
assert sum(c * c for c in s0) == R2


def rat(x, den=10 ** 12):
    return F(int(round(x * den)), den)


def sphere_point(p):
    d = [rat(p[i] - float(s0[i]), 10 ** 13) for i in range(3)]
    dd = sum(c * c for c in d); sd = sum(a * b for a, b in zip(s0, d))
    tau = -2 * sd / dd
    q = [s0[i] + tau * d[i] for i in range(3)]
    assert sum(c * c for c in q) == R2
    return q + [F(0)]


Q = [sphere_point(Xf[a][:3]) for a in range(4)]
assert max(abs(float(Q[a][i]) - Xf[a][i]) for a in range(4) for i in range(4)) < 1e-9
Y = [[rat(v) for v in x] for x in Xf[4:]]
pts = Q + Y; n = len(pts)
d2 = lambda u, v: sum((a - b) ** 2 for a, b in zip(u, v))
dot = lambda u, v: sum(a * b for a, b in zip(u, v))
# (1) weights: solve sum lam_a q_a = 0 (3 equations, coords 0..2), sum lam = 1 -- exact Gaussian elimination
A = [[Q[a][i] for a in range(4)] for i in range(3)] + [[F(1)] * 4]; b = [F(0)] * 3 + [F(1)]
M = [row[:] + [bb] for row, bb in zip(A, b)]
for c in range(4):
    piv = next(rw for rw in range(c, 4) if M[rw][c] != 0); M[c], M[piv] = M[piv], M[c]
    M[c] = [v / M[c][c] for v in M[c]]
    for rw in range(4):
        if rw != c and M[rw][c] != 0:
            M[rw] = [x - M[rw][c] * y for x, y in zip(M[rw], M[c])]
lam = [M[i][4] for i in range(4)]
assert all(l > 0 for l in lam), lam
assert all(sum(lam[a] * Q[a][i] for a in range(4)) == 0 for i in range(4)) and sum(lam) == 1
for y in Y:
    assert dot(y, y) < R2
    assert all(d2(y, q) <= 1 for q in Q)
assert all(d2(pts[i], pts[j]) <= 1 for i in range(n) for j in range(i))
# (2) PLE4 data
assert BETA * BETA > R2 - T2 / 4
t = [p[3] for p in pts]
slab = [i for i in range(4, n) if abs(t[i]) <= BETA]; cap = [i for i in range(4, n) if abs(t[i]) > BETA]
cellm = []
for i in range(n):
    g = sorted(((dot(pts[i], Q[a]), a) for a in range(4)), reverse=True)
    assert g[0][0] > g[1][0]; cellm.append(g[0][1])
assert all(cellm[a] == a for a in range(4))
far = lambda i, j: d2(pts[i], pts[j]) >= T2
frozen = list(range(4)) + slab
def ple4_list(i):
    return [c for c in range(5) if not any(far(i, z) and cellm[z] == c for z in frozen)]
lists = {i: ple4_list(i) for i in cap}
dead = [i for i in cap if lists[i] == [4]]
# range of slab heights for which the same classification holds: slab points t^2 < beta0^2 = r - T^2/4, cap points |t| > 47/100
B0SQ = R2 - T2 / 4
assert all(t[i] ** 2 < B0SQ for i in slab), 'a slab point is not below beta0'
assert all(abs(t[i]) > F(47, 100) for i in cap), 'a cap point is not above 47/100'
obs = [(i, j) for i in dead for j in dead if i < j and (t[i] > 0) != (t[j] > 0) and far(i, j)]
assert obs, 'no obstruction pair'
# (4) explicit SEP4-1 colouring found by SAT on the float graph, re-checked exactly here
D = np.sqrt(np.maximum(((Xf[:, None] - Xf[None]) ** 2).sum(2), 0))
Ls, _, _ = S.sep4_lists(Xf, 4, 0.99, 0.0)
E = [(i, j) for i in range(4, n) for j in range(4, i) if D[i, j] >= 0.99 - 1e-6]
col = S.list_colour(list(range(4, n)), E, Ls)
colour = {a: a for a in range(4)}; colour.update(col)
assert all(not (colour[i] == colour[j] and far(i, j)) for i in range(n) for j in range(i)), 'SEP4 colouring not proper exactly'
rec = {'claim': 'exact admissible Open4-regime set (r = 8/25) on which PLE4(T = 99/100, nearest-contact slab cells) fails for every beta in (beta0, 47/100), beta0^2 = r - T^2/4: '
                'two adjacent cap points in opposite caps both have PLE4 list {4}; the set is SEP4-1-colourable at the same T',
       'r2': str(R2), 'T2': str(T2), 'beta': str(BETA), 'weights': [str(l) for l in lam], 'n': n, 'slab': slab, 'cap': cap,
       'dead_cap_points': dead, 'obstruction_pairs': obs, 'cells': cellm, 'sep4_colouring': [colour[i] for i in range(n)],
       'contacts': [[str(c) for c in q] for q in Q], 'points': [[str(c) for c in y] for y in Y]}
json.dump(rec, open(OUT, 'w'))
print('EXACT OK: n', n, 'weights', [float(l) for l in lam], 'dead', dead, 'obstruction', obs, 'slab', len(slab), 'cap', len(cap))
