"""exactstar5.py — exact E_1 adversary from a starub5 OR treeub5 output (agent low5; 'owner' = index of the unit partner: a contact
(< 5) or an earlier point (>= 5); trees are built in insertion order): rational contacts on |p|^2 = R (exactify5's construction),
star points x = p_a + u' with u' a RATIONAL unit vector (inverse stereographic image of a rational point, |u' - u| ~ 1e-12), so
|x - p_a| = 1 EXACTLY; every other distance and |x|^2 < R are verified exactly (Fractions). Writes JSON {R, contacts, points (fraction
strings), owner, unit_pairs} and prints VERIFIED/FAILED. Usage: exactstar5.py CONF.json STAR.npz OUT.json [DEN=4096]"""
import sys, json, math, numpy as np
from fractions import Fraction as Fr
J = json.load(open(sys.argv[1])); Z = np.load(sys.argv[2]); X = Z['X']; owner = Z['owner']; OUT = sys.argv[3]
DEN = int(sys.argv[4]) if len(sys.argv) > 4 else 4096
P0 = np.array(J['P'], float); r0 = float(J['r']); assert np.allclose(X[:5], P0, atol=1e-12)
# input fidelity (reviewer 21:00 UTC): one integer owner per non-contact point, 0 <= owner_j < 5 + j
assert len(owner) == len(X) - 5, 'owner length'
assert all(float(a) == int(a) and 0 <= int(a) < 5 + j for j, a in enumerate(owner)), 'owner indices'
def four_squares(k):
    for a in range(math.isqrt(k), -1, -1):
        for b in range(min(a, math.isqrt(k - a * a)), -1, -1):
            for c in range(min(b, math.isqrt(k - a * a - b * b)), -1, -1):
                d2 = k - a * a - b * b - c * c; d = math.isqrt(d2)
                if d * d == d2 and d <= c: return (a, b, c, d)
k = int(round(r0 * DEN * DEN)); R = Fr(k, DEN * DEN); Nq = [Fr(t, DEN) for t in four_squares(k)]; sc = math.sqrt(float(R) / r0)
def rat(v, den=10 ** 12): return [Fr(round(float(t) * den), den) for t in v]
def second_point(base, centre, target):
    w_ = rat(np.array(target, float) - np.array([float(t) for t in base]))
    ww = sum(t * t for t in w_); nw = sum((base[i] - centre[i]) * w_[i] for i in range(4)); t = -2 * nw / ww
    return [base[i] + t * w_[i] for i in range(4)]
Pq = [second_point(Nq, [Fr(0)] * 4, sc * P0[a]) for a in range(5)]
assert all(sum(t * t for t in p) == R for p in Pq)
def rational_unit(u, den=2 ** 40):
    kk = int(np.argmin(u)); idx = [i for i in range(4) if i != kk]
    t = [Fr(round(u[i] / (1 - u[kk]) * den), den) for i in idx]; s = sum(x * x for x in t)
    v = [None] * 4
    for j, i in enumerate(idx): v[i] = 2 * t[j] / (s + 1)
    v[kk] = (s - 1) / (s + 1); return v
pts = []
def exact_of(i): return Pq[i] if i < 5 else pts[i - 5]
for j, (x, a) in enumerate(zip(X[5:], owner)):
    a = int(a); assert a < 5 + j, 'parent must precede the point'
    u = x - X[a]; u = u / np.linalg.norm(u); v = rational_unit(u)
    assert sum(t * t for t in v) == 1
    base = exact_of(a); pts.append([base[i] + v[i] for i in range(4)])
ok = True; why = []
def d2(p, q): return sum((p[i] - q[i]) ** 2 for i in range(4))
if not all(d2(Pq[a], Pq[b]) <= 1 for a in range(5) for b in range(a + 1, 5)): ok = False; why.append('contacts')
unit_cc = [[a, b] for a in range(5) for b in range(a + 1, 5) if d2(Pq[a], Pq[b]) == 1]      # contact-contact unit pairs (recorded)
if not all(sum(t * t for t in p) < R for p in pts): ok = False; why.append('ball')
parent_ok = all(sum((pts[j][i] - exact_of(int(a))[i]) ** 2 for i in range(4)) == 1 for j, a in enumerate(owner))
if not parent_ok: ok = False; why.append('parent pair not unit')
unit = list(unit_cc)
for j, (p, a) in enumerate(zip(pts, owner)):
    for b in range(5):
        v = d2(p, Pq[b])
        if v > 1: ok = False; why.append('point-contact'); break
        if v == 1: unit.append([b, 5 + j])
    if not ok: break
for i in range(len(pts)):
    for j in range(i + 1, len(pts)):
        v = d2(pts[i], pts[j])
        if v > 1: ok = False; why.append('point-point'); break
        if v == 1: unit.append([5 + i, 5 + j])
    if not ok: break
# exact barycentric weights of o = 0 (Gauss-Jordan over Fractions): five contacts with o interior
M = [[Pq[a][i] for a in range(5)] + [Fr(0)] for i in range(4)] + [[Fr(1)] * 5 + [Fr(1)]]
for c in range(5):
    piv = next((rr for rr in range(c, 5) if M[rr][c] != 0), None)
    if piv is None: ok = False; why.append('affinely dependent'); break
    M[c], M[piv] = M[piv], M[c]; pv = M[c][c]; M[c] = [t / pv for t in M[c]]
    for rr in range(5):
        if rr != c and M[rr][c] != 0: f = M[rr][c]; M[rr] = [x - f * y for x, y in zip(M[rr], M[c])]
lamq = [M[i][5] for i in range(5)]
if not all(l > 0 for l in lamq): ok = False; why.append('o not interior')
if not (Fr(3, 10) <= R <= Fr(3, 8)): ok = False; why.append('R range')
lam = np.array([float(l) for l in lamq])
if ok:   # written only when VERIFIED (reviewer: file existence is not verification); the verdict is stored in the file
    json.dump({'R': str(R), 'contacts': [[str(t) for t in p] for p in Pq], 'points': [[str(t) for t in p] for p in pts], 'owner': [int(a) for a in owner],
               'unit_pairs': unit, 'verdict': 'VERIFIED (exactstar5.py)', 'src': [sys.argv[1], sys.argv[2]]}, open(OUT, 'w'))
print(json.dumps({'out': OUT, 'R': str(R), 'n_points': len(pts), 'exact_unit_pairs': len(unit), 'contact_contact_unit_pairs': len(unit_cc), 'lam_min': float(lam.min()), 'verdict': 'VERIFIED' if ok else 'FAILED ' + ','.join(why)}))
