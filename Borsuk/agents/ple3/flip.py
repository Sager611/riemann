r"""flip.py - (NUMERICAL, SLSQP multi-start) test of Lemma FLIP for the ARC rule: is there an admissible configuration
x, y (cross-cell, T-far, b-angles both in A_3(alpha) = [alpha+60, alpha+180)), x' (same closed cell as x, T-far from x) and y' (same
closed cell as y, T-far from y) with BOTH x', y' in A_O(alpha) = [alpha-60, alpha+60)?  All four patch points (|b| >= beta) in Omega_3,
pairwise <= 1.  Maximises the minimal slack of the angular memberships; FLIP holds numerically if the best slack stays < 0.
usage: flip.py r A B [starts] [seed] [RIGID]"""
import sys, math, os
import numpy as np
from scipy.optimize import minimize
r = float(sys.argv[1]); A = float(sys.argv[2]); B = float(sys.argv[3])
NS = int(sys.argv[4]) if len(sys.argv) > 4 else 100; seed = int(sys.argv[5]) if len(sys.argv) > 5 else 1
RIG = float(sys.argv[6]) if len(sys.argv) > 6 else 0.0
T2 = 0.998001; beta = 0.25; rng = np.random.default_rng(seed); R = math.sqrt(r)
ang = np.radians([90, 90 + A, 90 + A + B]); P = np.c_[R * np.cos(ang), R * np.sin(ang)]; P4 = np.c_[P, np.zeros((3, 2))]
def cellc(z, k):
    u = z[:2]; dk = ((u - P[k]) ** 2).sum(); return [((u - P[j]) ** 2).sum() - dk - RIG for j in range(3) if j != k]
def rel(b, al):   # angle of b relative to alpha, in degrees, in (-180, 180]
    a = math.degrees(math.atan2(b[1], b[0])) - al; return (a + 180) % 360 - 180
def run(c, cp, v0):
    def unpack(v): return v[0:4], v[4:8], v[8:12], v[12:16], v[16]
    def cons(v):
        x, y, xp, yp, al = unpack(v); out = []
        for z in (x, y, xp, yp): out += [r - z @ z, *(1 - ((z[None] - P4) ** 2).sum(1)), z[2:] @ z[2:] - beta ** 2]
        out += cellc(x, c) + cellc(xp, c) + cellc(y, cp) + cellc(yp, cp)
        u = x[:2]; out.append(((u - P[cp]) ** 2).sum() - ((u - P[c]) ** 2).sum() - 1e-6)
        u = y[:2]; out.append(((u - P[c]) ** 2).sum() - ((u - P[cp]) ** 2).sum() - 1e-6)
        Z = np.array([x, y, xp, yp]); D = ((Z[:, None] - Z[None]) ** 2).sum(-1)
        out += [D[0, 1] - T2, D[0, 2] - T2, D[1, 3] - T2]
        out += list(1 - D[np.triu_indices(4, 1)])
        return np.array(out)
    def slack(v):
        x, y, xp, yp, al = unpack(v)
        s = []
        for z in (x, y):                     # in [alpha+60, alpha+180): rel in [60, 180)
            t = rel(z[2:], al); s += [t - 60, 180 - t]
        for z in (xp, yp):                   # in [alpha-60, alpha+60)
            t = rel(z[2:], al); s += [t + 60, 60 - t]
        return min(s)
    o = minimize(lambda v: -slack(v), v0, constraints=[{'type': 'ineq', 'fun': cons}], method='SLSQP', options={'maxiter': 500, 'ftol': 1e-12})
    if cons(o.x).min() < -1e-9: return None
    return slack(o.x), o.x
best = (-1e9, None, None)
for t in range(NS):
    c, cp = rng.choice(3, size=2, replace=False); al = rng.uniform(0, 360)
    def pt(k, a):
        th = math.radians(a); s = rng.uniform(0.28, R); u = P[k] * rng.uniform(0.0, 0.9) + rng.normal(scale=0.05, size=2)
        return np.r_[u, s * math.cos(th), s * math.sin(th)]
    v0 = np.r_[pt(c, al + rng.uniform(60, 180)), pt(cp, al + rng.uniform(60, 180)), pt(c, al + rng.uniform(-60, 60)), pt(cp, al + rng.uniform(-60, 60)), al]
    res = run(c, cp, v0)
    if res and res[0] > best[0]: best = (res[0], res[1], (c, cp))
print(f'r={r} A={A} B={B} RIGID={RIG} starts={NS}: best min slack {best[0]:.3f} deg (FLIP {"FAILS" if best[0] > 0 else "holds numerically"}) cells {best[2]}')
if best[1] is not None:
    v = best[1]; al = v[16]
    for name, z in zip(('x', 'y', "x'", "y'"), (v[0:4], v[4:8], v[8:12], v[12:16])):
        print(f'  {name}: u=({z[0]:+.3f},{z[1]:+.3f}) |b|={np.linalg.norm(z[2:]):.3f} rel-angle {rel(z[2:], al):7.2f} cell {int(np.argmin(((z[:2]-P)**2).sum(1)))}')
