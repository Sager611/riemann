r"""b1_build.py - build an EXACT admissible set at r = 8/25 refuting U2 for conflicted patch points (barrier B1):
contacts p_0..p_2 rational on |p|^2 = 8/25 (central angles ~124/112/124); x (cell 1), y (cell 2) T-far with <b_x, b_y> > 0;
x' (cell 1, outside the 1/20-thickening of the other cells) T-far from x; y' likewise for y; all |b| > 1/4; all pairwise <= 1.
Float optimisation with margins, then rounding to rationals (denominator 10^9); exact check in b1_check.py.  Writes b1_set.json."""
import math, json, sys
import numpy as np
from fractions import Fraction as F
from scipy.optimize import minimize
r = F(8, 25)
def rat_rot(target_deg, base=(F(2, 5), F(2, 5)), N=400):
    """rational point on |p|^2 = 8/25 near angle target: rotate (2/5, 2/5) (angle 45) by a rational rotation"""
    best = None
    for m in range(1, N):
        for n in range(-N, N):
            if m == 0 and n == 0: continue
            q = m * m + n * n; c = F(m * m - n * n, q); s = F(2 * m * n, q)
            ang = math.degrees(math.atan2(float(s), float(c)))
            a = (45 + ang) % 360; err = min(abs(a - target_deg), 360 - abs(a - target_deg))
            if best is None or err < best[0]:
                best = (err, (base[0] * c - base[1] * s, base[0] * s + base[1] * c))
        if best[0] < 1e-3: break
    return best[1]
P = [rat_rot(90.0, N=80), rat_rot(214.0, N=80), rat_rot(326.0, N=80)]
for p in P: assert p[0] ** 2 + p[1] ** 2 == r
Pf = np.array([[float(a), float(b)] for a, b in P]); P4 = np.c_[Pf, np.zeros((3, 2))]
angs = [math.degrees(math.atan2(p[1], p[0])) % 360 for p in Pf]
print('contacts angles', [round(a, 4) for a in angs], 'sides', [round(float(math.dist(Pf[i], Pf[j])), 5) for i, j in ((0, 1), (1, 2), (0, 2))])
rf = float(r); T2 = 0.998001; M = 2e-6; TH = 0.05
def cellc(z, k, thick=0.0):
    u = z[:2]; dk = ((u - Pf[k]) ** 2).sum(); return [((u - Pf[j]) ** 2).sum() - dk - thick - M for j in range(3) if j != k]
def cons(v):
    x, y, xp, yp = v[:4], v[4:8], v[8:12], v[12:16]; out = []
    for z in (x, y, xp, yp): out += [rf - z @ z - M, *(1 - ((z[None] - P4) ** 2).sum(1) - M), z[2:] @ z[2:] - 1 / 16 - M]
    out += cellc(x, 1) + cellc(xp, 1, TH) + cellc(y, 2) + cellc(yp, 2, TH)
    Z = np.array([x, y, xp, yp]); D = ((Z[:, None] - Z[None]) ** 2).sum(-1)
    out += [D[0, 1] - T2 - M, D[0, 2] - T2 - M, D[1, 3] - T2 - M]
    out += list(1 - D[np.triu_indices(4, 1)] - M)
    return np.array(out)
def obj(v):
    bx, by = v[2:4], v[6:8]; return -(bx @ by) / math.sqrt((bx @ bx) * (by @ by))
rng = np.random.default_rng(1); best = None; worst_viol = []
R = math.sqrt(rf)
def rand_pt(k, thick=0.0):
    for _ in range(2000):
        u = rng.uniform(-R, R, 2); b = rng.normal(size=2); b /= np.linalg.norm(b); s = rng.uniform(0.25, R)
        z = np.r_[u, s * b]
        if z @ z <= rf and (((z[None] - P4) ** 2).sum(1) <= 1).all() and min(cellc(z, k, thick)) >= 0: return z
    return None
for t in range(200):
    pts0 = [rand_pt(1), rand_pt(2), rand_pt(1, TH), rand_pt(2, TH)]
    if any(p is None for p in pts0): continue
    o = minimize(obj, np.concatenate(pts0), constraints=[{'type': 'ineq', 'fun': cons}], method='SLSQP', options={'maxiter': 800, 'ftol': 1e-14})
    worst_viol.append(cons(o.x).min())
    if cons(o.x).min() >= -1e-10 and (best is None or o.fun < best[0]): best = (o.fun, o.x)
print('feasible runs', sum(w >= 0 for w in worst_viol), 'of', len(worst_viol), 'viol', np.round(sorted(worst_viol)[-5:], 6))
c = -best[0]; print('best cos b-angle', c, 'angle', math.degrees(math.acos(c)))
v = best[1]; S = 10 ** 9
pts = [[F(round(float(t) * S), S) for t in v[4 * i:4 * i + 4]] for i in range(4)]
out = {'r': '8/25', 'T2': '998001/1000000', 'beta2': '1/16', 'thick': '1/20',
       'contacts': [[str(a), str(b), '0', '0'] for a, b in P], 'x': [str(t) for t in pts[0]], 'y': [str(t) for t in pts[1]],
       'xp': [str(t) for t in pts[2]], 'yp': [str(t) for t in pts[3]], 'cells': {'x': 1, 'xp': 1, 'y': 2, 'yp': 2}}
json.dump(out, open('Borsuk/agents/ple3/b1_set.json', 'w'), indent=1)
print('written b1_set.json')
