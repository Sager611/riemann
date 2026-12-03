"""exact_ple4obs.py (agent sep4): EXACT 14-point refutation of PLE4 at the regular crux configuration r = 1/3 (contacts (±1,±1,±1,0)/3,
even sign patterns), T = 99/100.  Float search (SLSQP, strict margins) for 10 points: y- (south cap), y+ (north cap), killers z_k of y-
and w_k of y+ in the slab, one per nearest-contact cell k = 0..3; then rounding to denominator 10^12 and exact checks (Fractions):
 Open4 regime (diam <= 1, inside the ball strictly, within 1 of every contact; weights 1/4); slab |t| < beta0 for the 8 killers and
 |t| > TCAP for y-, y+ (so the obstruction holds for EVERY beta in (beta0, TCAP)); exact strict cell margins; |y- - y+|^2 >= T^2,
 |y- - z_k|^2 >= T^2, |y+ - w_k|^2 >= T^2: both cap points have PLE4 list {4} and are adjacent.  Also an explicit SEP4-1 colouring.
Usage: exact_ple4obs.py OUT.json"""
import sys, json, os
from fractions import Fraction as F
import numpy as np
from scipy.optimize import minimize
T = 0.99; r = 1 / 3; OUT = sys.argv[1]
V = np.array([[1, 1, 1], [1, -1, -1], [-1, 1, -1], [-1, -1, 1]], float) / 3
P = np.hstack([V, np.zeros((4, 1))]); N = np.array([0, 0, 0, 1.0])
beta0 = np.sqrt(r - T * T / 4); TCAP = 0.45
HERE = os.path.dirname(os.path.abspath(__file__))
W = np.load(os.path.join(HERE, 'aws', 'pleadv_reg_0.3200_cex.npy'))
IDX = [15, 17, 9, 13, 12, 8, 7, 18, 14, 16]
def cons(w):
    Z = w[:40].reshape(10, 4); s = w[40]; out = []
    for z in Z:
        out += [r - 1e-6 - z @ z] + list(1 - 1e-6 - ((z - P) ** 2).sum(1))
    for i in range(10):
        for j in range(i):
            out.append(1 - 1e-6 - ((Z[i] - Z[j]) ** 2).sum())
    ym, yp = Z[0], Z[1]
    out += [-(ym @ N) - TCAP, (yp @ N) - TCAP, ((ym - yp) ** 2).sum() - T * T - s]
    for k in range(4):
        for z, y in ((Z[2 + k], ym), (Z[6 + k], yp)):
            out += [beta0 - 1e-4 - (z @ N), beta0 - 1e-4 + (z @ N), ((y - z) ** 2).sum() - T * T - s]
            out += [z @ P[k] - z @ P[b] - 1e-3 for b in range(4) if b != k]
    return np.array(out)
rng = np.random.default_rng(7); best = None
base = W[IDX] * np.sqrt(r / 0.32)
for st in range(20):
    w0 = np.r_[(base + (rng.normal(size=base.shape) * 0.02 if st else 0)).ravel(), 0.0]
    res = minimize(lambda w: -w[40], w0, method='SLSQP', constraints=[{'type': 'ineq', 'fun': cons}], options={'maxiter': 3000, 'ftol': 1e-14})
    if cons(res.x).min() >= -1e-10 and (best is None or res.x[40] > best[40]):
        best = res.x
assert best is not None and best[40] > 1e-3, 'no float witness'
Zf = best[:40].reshape(10, 4)
# exact
R2 = F(1, 3); T2 = F(9801, 10000)
Q = [[F(int(round(c * 3)), 3) for c in p] for p in P]
assert all(sum(c * c for c in q) == R2 for q in Q)
Zq = [[F(int(round(c * 10 ** 12)), 10 ** 12) for c in z] for z in Zf]
pts = Q + Zq; n = len(pts)
d2 = lambda u, v: sum((a - b) ** 2 for a, b in zip(u, v)); dot = lambda u, v: sum(a * b for a, b in zip(u, v))
lam = [F(1, 4)] * 4
assert all(sum(lam[a] * Q[a][i] for a in range(4)) == 0 for i in range(4))
for z in Zq:
    assert dot(z, z) < R2 and all(d2(z, q) <= 1 for q in Q)
assert all(d2(pts[i], pts[j]) <= 1 for i in range(n) for j in range(i))
B0SQ = R2 - T2 / 4                               # beta0^2 = r - T^2/4 (exact); slab: t^2 < beta0^2; caps: |t| > TCAP
t = [p[3] for p in pts]
ym, yp = 4, 5; kill_m = [6, 7, 8, 9]; kill_p = [10, 11, 12, 13]
assert -t[ym] > F(45, 100) and t[yp] > F(45, 100)
assert all(t[i] ** 2 < B0SQ for i in kill_m + kill_p)
def cell(i):
    g = sorted(((dot(pts[i], Q[a]), a) for a in range(4)), reverse=True); assert g[0][0] > g[1][0]; return g[0][1]
assert [cell(i) for i in kill_m] == [0, 1, 2, 3] and [cell(i) for i in kill_p] == [0, 1, 2, 3]
assert d2(pts[ym], pts[yp]) >= T2
assert all(d2(pts[ym], pts[i]) >= T2 for i in kill_m) and all(d2(pts[yp], pts[i]) >= T2 for i in kill_p)
# SEP4-1 colouring: contacts 0..3; try all colourings of the 10 non-contacts by brute force over lists (small)
far = lambda i, j: d2(pts[i], pts[j]) >= T2
import itertools
lists = [[c for c in range(5) if c == 4 or not far(i, c)] for i in range(4, n)]
found = None
order = list(range(4, n))
def bt(k, col):
    global found
    if found is not None: return
    if k == len(order): found = dict(col); return
    i = order[k]
    for c in lists[k]:
        if all(not (col.get(j) == c and far(i, j)) for j in col):
            col[i] = c; bt(k + 1, col); del col[i]
bt(0, {a: a for a in range(4)})
assert found is not None
rec = {'claim': 'exact admissible Open4-regime set at the regular crux configuration (r = 1/3, contacts (±1,±1,±1,0)/3) on which PLE4 '
                '(nearest-contact frozen slab |t| <= beta, independent caps, T = 99/100) fails for every beta in (beta0, 9/20): the two cap points '
                'have PLE4 list {4} and are adjacent; the same set is SEP4-1-colourable',
       'r2': '1/3', 'T2': str(T2), 'beta0_sq': str(B0SQ), 'tcap': '9/20', 'min_float_slack': float(best[40]),
       'roles': {'y_minus': ym, 'y_plus': yp, 'killers_of_y_minus_cells_0123': kill_m, 'killers_of_y_plus_cells_0123': kill_p},
       'sep4_colouring': [found[i] for i in range(n)], 'contacts': [[str(c) for c in q] for q in Q], 'points': [[str(c) for c in z] for z in Zq]}
json.dump(rec, open(OUT, 'w'))
print('EXACT OK: 14 points, float slack', best[40], 't(y-)', float(t[ym]), 't(y+)', float(t[yp]), 'SEP4 colouring', [found[i] for i in range(n)])
