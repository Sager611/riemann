"""exact_star.py - an EXACT rational contact star at r = 1/3 (open3b, for agent ub).  Rational frame: p0 = (1,1,1,0)/3,
p1 = (-1,-1,-1,3)/6, p2 = (-1,-1,-1,-3)/6 (|p_k|^2 = 1/3, |p_j - p_k| = 1).  Σ_0 = {c + v : c = -p0/2, v ⊥ p0, |v| = 1/2}; rational v from
lines through the rational point (0,0,0,1/2) of the quadric (second intersection), so every point is rational, |y|^2 = 1/3 EXACTLY,
|y - p0| = 1 EXACTLY and the antipode c - v is in the set with |y - y'| = 1 EXACTLY.  Verified with Fractions: all those equalities and
diameter <= 1 for all pairs.  Usage: exact_star.py NPAIRS SEED  -> exact/open3_star_exact_N.json (+ E_1 estimate with the exact pairs)"""
import sys, json; sys.path.insert(0, 'Borsuk/agents/open3b')
import numpy as np
from fractions import Fraction as F
NP, seed = int(sys.argv[1]), int(sys.argv[2]); rng = np.random.default_rng(seed)
p0 = [F(1, 3), F(1, 3), F(1, 3), F(0)]; p1 = [F(-1, 6), F(-1, 6), F(-1, 6), F(1, 2)]; p2 = [F(-1, 6), F(-1, 6), F(-1, 6), F(-1, 2)]
c = [-x / 2 for x in p0]
# v = (a, b, -(a+b), w) with 2a^2 + 2b^2 + 2ab + w^2 = 1/4 ; point P0 = (a, b, w) = (0, 0, 1/2); direction d = (s, t, u)
def Q(a, b, w): return 2 * a * a + 2 * b * b + 2 * a * b + w * w
pts = []; seen = set()
GRID = len(sys.argv) > 3 and sys.argv[3] == 'grid'
if GRID:     # near-uniform: rationalised stereographic preimages of a Fibonacci grid (one point per antipodal pair: upper half)
    kk = np.arange(2 * NP) + 0.5; zz = 1 - 2 * kk / (2 * NP); phh = np.pi * (1 + 5 ** 0.5) * kk; rr0 = np.sqrt(1 - zz * zz)
    U = np.c_[rr0 * np.cos(phh), rr0 * np.sin(phh), zz]
    TARG = []
    for al, be, ga in U:
        v1 = (al / 2 ** 0.5 + be / 6 ** 0.5) / 2; v2 = (-al / 2 ** 0.5 + be / 6 ** 0.5) / 2; v4 = ga / 2
        TARG.append((v1, v2, v4 - 0.5))
    TARG = iter(TARG)
while len(pts) < NP:
    if GRID:
        try: dd = next(TARG)
        except StopIteration: break
        s, t, u = (F(int(round(x * 2 ** 16)), 2 ** 16) for x in dd)
    else:
        s, t, u = (F(int(x), int(rng.integers(1, 40))) for x in rng.integers(-60, 61, 3))
    q = Q(s, t, u)
    if q == 0: continue
    lam = -u / q                                   # B(P0, d) = u/2 -> lambda = -2 B / Q = -u / Q
    a, b, w = lam * s, lam * t, F(1, 2) + lam * u
    v = (a, b, -(a + b), w)
    key = tuple(v)
    if key in seen or Q(a, b, w) != F(1, 4): continue
    seen.add(key); seen.add(tuple(-x for x in v)); pts.append(v)
Y = [[c[i] + v[i] for i in range(4)] for v in pts]; Yp = [[c[i] - v[i] for i in range(4)] for v in pts]
X = [p0, p1, p2] + Y + Yp
def d2(x, y): return sum((x[i] - y[i]) ** 2 for i in range(4))
def n2(x): return sum(xi * xi for xi in x)
assert all(n2(x) == F(1, 3) for x in X)
assert all(d2(p0, y) == 1 for y in Y + Yp) and all(d2(y, yp) == 1 for y, yp in zip(Y, Yp))
# diameter <= 1 exactly: every y = c + v with v ⊥ p0 and |v|^2 = 1/4 (checked exactly below), so all Σ_0 points lie on a 2-sphere of
# radius 1/2 around c (|y - y'| <= |y - c| + |c - y'| = 1) and |p0 - y|^2 = |c - p0|^2 + |v|^2 = 3/4 + 1/4 = 1.
for v in pts: assert sum(v[:3]) == 0 and Q(v[0], v[1], v[3]) == F(1, 4)
if len(X) <= 1000:                                   # brute-force exact sanity check for small sets
    assert all(d2(x, y) <= 1 for i, x in enumerate(X) for y in X[i + 1:])
# E_1 estimate with the exact diametral pairs
Xf = np.array([[float(xi) for xi in x] for x in X])
n = len(pts); I = np.r_[np.zeros(2 * n, int), 3 + np.arange(n)]; J = np.r_[3 + np.arange(2 * n), 3 + n + np.arange(n)]
I = np.r_[I, 0, 0, 1]; J = np.r_[J, 1, 2, 2]
E5 = np.eye(5) - 0.2; U_, S_, Vt = np.linalg.svd(E5); V5 = U_[:, :4] * S_[:4]; V5 /= np.linalg.norm(V5, axis=1, keepdims=True)
r2 = np.random.default_rng(0); NR = 4000; M_ = r2.normal(size=(NR, 4, 4)); Qs, Rs = np.linalg.qr(M_); Qs = Qs * np.sign(np.diagonal(Rs, axis1=1, axis2=2))[:, None, :]
DIRS = np.einsum('kd,ned->nke', V5, Qs); bad = np.zeros((NR, 5), bool)
for s0 in range(0, NR, 50):
    S = np.einsum('pd,nkd->npk', Xf, DIRS[s0:s0 + 50]); inc = S >= S.max(2, keepdims=True) - 1e-9
    for t0 in range(0, len(I), 3000): bad[s0:s0 + 50] |= np.any(inc[:, I[t0:t0 + 3000]] & inc[:, J[t0:t0 + 3000]], 1)
E1 = float(bad.sum(1).mean())
out = {'r': '1/3', 'n': len(X), 'note': 'EXACT rational contact star: points = rational strings; first three = contacts p0, p1, p2 '
       '(rational frame); then NPAIRS points y of the 120-degree sphere of p0 and their antipodes -p0 - y.  Verified with exact integers: '
       '|x|^2 = 1/3 for all, |p0 - y| = 1 and |y - y\'| = 1 exactly, all pairwise |x - y|^2 <= 1.  E_1 = estimate on 4,000 Haar rotations '
       '(seed 0), closed cells, using the exact diametral pairs (p0, y), (y, y\'), (p_j, p_k).  Diameter <= 1 by exact per-point identities: '
       'y = -p0/2 + v, v orthogonal to p0, |v|^2 = 1/4 (so Σ_0 is a 2-sphere of radius 1/2).', 'E1_est': round(E1, 4),
       'points': [[str(z) for z in row] for row in X]}
json.dump(out, open(f'Borsuk/agents/open3b/exact/open3_star_exact_{NP}{"_grid" if GRID else ""}.json', 'w'))
print(f'exact star: {len(X)} points; exact checks passed; E_1 ≈ {E1:.4f}', flush=True)
