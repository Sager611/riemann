r"""b1_check.py - EXACT check (fractions) of the barrier set b1_set.json: contacts on |p|^2 = r, centre strictly inside their triangle;
x, y, x', y' in Omega_3(r) (|z|^2 <= r, |z - p_k|^2 <= 1) with |b|^2 > 1/16 (patch); x, x' in closed W-Voronoi cell 1, y, y' in cell 2;
x' and y' outside the 1/20-thickening of the other cells; x not in closed cell 2 and y not in closed cell 1 (cross pair);
|x-y|^2, |x-x'|^2, |y-y'|^2 >= T^2; all pairwise squared distances (contacts included) <= 1; <b_x, b_y> > 0 (b-angle < 90 deg)."""
import json, sys
from fractions import Fraction as F
d = json.load(open(sys.argv[1] if len(sys.argv) > 1 else 'Borsuk/agents/ple3/b1_set.json'))
r = F(d['r']); T2 = F(d['T2']); B2 = F(d['beta2']); TH = F(d['thick'])
P = [[F(t) for t in p] for p in d['contacts']]; Z = {k: [F(t) for t in d[k]] for k in ('x', 'y', 'xp', 'yp')}
sq = lambda a, b: sum((s - t) ** 2 for s, t in zip(a, b)); nrm = lambda a: sum(t * t for t in a)
ok = True
def need(c, msg):
    global ok
    if not c: ok = False; print('FAIL', msg)
for p in P: need(nrm(p) == r and p[2] == 0 and p[3] == 0, 'contact on sphere, in W')
# centre strictly inside the contact triangle: solve 0 = l0 p0 + l1 p1 + l2 p2, sum l = 1 (2x2 Cramer)
(a, b), (c, e), (g, h) = [(p[0], p[1]) for p in P]
det = (c - a) * (h - b) - (g - a) * (e - b)
l1 = ((0 - a) * (h - b) - (g - a) * (0 - b)) / det; l2 = ((c - a) * (0 - b) - (0 - a) * (e - b)) / det; l0 = 1 - l1 - l2
need(min(l0, l1, l2) > 0, 'centre strictly inside the triangle')
pts = list(P) + [Z[k] for k in ('x', 'y', 'xp', 'yp')]
for i in range(len(pts)):
    for j in range(i + 1, len(pts)): need(sq(pts[i], pts[j]) <= 1, f'pair {i},{j} <= 1')
def dW(z, k): return (z[0] - P[k][0]) ** 2 + (z[1] - P[k][1]) ** 2
for k, cell in (('x', 1), ('xp', 1), ('y', 2), ('yp', 2)):
    z = Z[k]; need(nrm(z) <= r, f'{k} in ball'); need(all(sq(z, p) <= 1 for p in P), f'{k} in Omega_3')
    need(z[2] ** 2 + z[3] ** 2 > B2, f'{k} in patch')
    need(all(dW(z, cell) <= dW(z, j) for j in range(3)), f'{k} in closed cell {cell}')
for k, cell in (('xp', 1), ('yp', 2)):
    need(all(dW(Z[k], j) - dW(Z[k], cell) > TH for j in range(3) if j != cell), f'{k} outside the {TH}-thickening of the other cells')
need(dW(Z['x'], 2) > dW(Z['x'], 1), 'x not in closed cell 2'); need(dW(Z['y'], 1) > dW(Z['y'], 2), 'y not in closed cell 1')
for u, v in (('x', 'y'), ('x', 'xp'), ('y', 'yp')): need(sq(Z[u], Z[v]) >= T2, f'{u}-{v} T-far')
ip = Z['x'][2] * Z['y'][2] + Z['x'][3] * Z['y'][3]; need(ip > 0, '<b_x, b_y> > 0')
import math
bx, by = [float(t) for t in Z['x'][2:]], [float(t) for t in Z['y'][2:]]
ang = math.degrees(math.acos(float(ip) / math.hypot(*bx) / math.hypot(*by)))
print(f'r = {r}, T^2 = {T2}: b-angle(x, y) = {ang:.4f} deg (float, for information); |x-y|^2 = {float(sq(Z["x"], Z["y"])):.7f}')
print('ALL EXACT CHECKS PASSED' if ok else 'CHECK FAILED')
